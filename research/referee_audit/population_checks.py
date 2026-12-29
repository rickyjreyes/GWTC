"""Retrospective model-comparison and coordinate checks, training-only fit.
Gaussian mixtures represent phenomenological detected-event populations, not
astrophysical channel identification or selection-corrected density models.
"""
from independent import *
from sklearn.model_selection import KFold
from scipy.special import logsumexp
from scipy.interpolate import BSpline
from scipy.optimize import minimize
from scipy.integrate import trapezoid

train,y5,y6=mass_split()
R=np.random.default_rng(SEED+1)
folds=list(KFold(5,shuffle=True,random_state=SEED).split(train))
# Same folds for all GMM sizes; choose model using only CV training scores.
models=[]
for j in range(1,7):
    score=[]
    for tr,te in folds:
        g=GaussianMixture(j,random_state=SEED,n_init=10,reg_covar=1e-4).fit(train[tr,None])
        score.extend(g.score_samples(train[te,None]))
    g=GaussianMixture(j,random_state=SEED,n_init=10,reg_covar=1e-4).fit(train[:,None])
    models.append({"components":j,"cv_loglik":float(sum(score)),"BIC":float(g.bic(train[:,None])),"training_loglik":float(g.score(train[:,None])*len(train)),"GWTC5_loglik":float(g.score(y5[:,None])*len(y5)),"GWTC6_loglik":float(g.score(y6[:,None])*len(y6)),"means":g.means_[:,0].tolist(),"standard_deviations":np.sqrt(g.covariances_[:,0,0]).tolist(),"weights":g.weights_.tolist()})
best=max(models,key=lambda d:d["cv_loglik"])
# Independent fixed-k score calibration at fitted mixture, 200k draws.
g=GaussianMixture(best["components"],random_state=SEED,n_init=10,reg_covar=1e-4).fit(train[:,None])
def sample(n):
 ids=R.choice(len(g.weights_),n,p=g.weights_)
 return g.means_[ids,0]+np.sqrt(g.covariances_[ids,0,0])*R.standard_normal(n)
res={l:mc(d,sample,n=200000) for l,d in [("GWTC5",y5),("GWTC6",y6)]}
# Full physically equivalent model coordinate change, not a new search.
# Under u=M, u=log10(M), u=M^2 all ratios cancel the same Jacobian.
coords={}
for l,x in [("GWTC5",y5),("GWTC6",y6)]:
 q0=kde_log(x,train,H); q1=q0+a*np.cos(K*x)+b*np.sin(K*x)-np.log(Z)
 for name,jac in [("mass",x),("log10_mass",np.full(len(x),-np.log(np.log(10)))),("mass_squared",np.log(2)+2*x)]:
    delta=2*np.sum((q1-jac)-(q0-jac))
    coords[l+"_"+name]={"T":float(delta),"difference":float(delta-stat(x))}
# Fit flexible spline log-density on a fixed support including training support
# plus 1 log unit at each end. Use 6, 10, 14 basis functions and roughness
# penalty chosen from training folds; fixed support is a retrospective design.
lo,hi=train.min()-1,train.max()+1
xx=np.linspace(lo,hi,2048)
def design(x,n):
    knots=np.r_[[lo]*4,np.linspace(lo,hi,n-2)[1:-1],[hi]*4]
    return BSpline.design_matrix(x,knots,3,extrapolate=False).toarray()[:,:-1]
def spline_fit(x,n,lam):
    X=design(x,n); Q=design(xx,n)
    delta=xx[1]-xx[0]; weights=np.ones(len(xx))*delta; weights[[0,-1]]/=2
    D=np.diff(np.eye(X.shape[1]+1),n=2,axis=0)[:,:-1]
    def f(v):
      eta=Q@v; z=logsumexp(eta,b=weights); p=np.exp(eta-z)*weights
      return len(x)*z-X.sum(0)@v+lam*np.sum((D@v)**2), len(x)*(p@Q)-X.sum(0)+2*lam*D.T@(D@v)
    r=minimize(f,np.zeros(X.shape[1]),jac=True,method="L-BFGS-B",options={"maxiter":1000})
    v=r.x; z=logsumexp(Q@v,b=weights)
    return lambda y:design(y,n)@v-z, r.success
spline=[]
for n in [6,10,14]:
    for lam in [.01,.1,1,10]:
        cv=0; success=True
        for tr,te in folds:
            f,ok=spline_fit(train[tr],n,lam);cv+=sum(f(train[te]));success &=ok
        f,ok=spline_fit(train,n,lam)
        spline.append({"n_basis_requested":n,"lambda":lam,"cv_loglik":float(cv),"GWTC5_loglik":float(sum(f(y5))),"GWTC6_loglik":float(sum(f(y6))),"converged":bool(success and ok)})
# Compare reference likelihood scores on both held-out sets.
reference={l:{"KDE":float(sum(kde_log(x,train,H))),"tilted_KDE":float(sum(kde_log(x,train,H))+stat(x)/2)} for l,x in [("GWTC5",y5),("GWTC6",y6)]}
# Missing selection: counts by FAR/PE and observational run, not a correction.
ledger=pd.read_csv(V6/"results/gwtc6_event_ledger.csv")
missing=ledger.groupby("disposition").size().to_dict()
out={"schema":"RETROSPECTIVE_POPULATION_CHECKS","reference_loglik":reference,"gmm_training_only_cv":models,"gmm_cv_winner":best["components"],"gmm_cv_winner_fixed_score_null":res,"spline_training_only_cv":spline,"spline_cv_winner":max(spline,key=lambda s:s["cv_loglik"]),"coordinate_equivalence":coords,"GWTC6_eligibility":missing,"limit":"Conditional detected-event models; no injection calibration, nuisance or PE integration."}
(OUT/"population_checks.json").write_text(json.dumps(out,indent=2,default=lambda v:v.item() if isinstance(v,np.generic) else str(v))+"\n")
print(json.dumps(out,indent=2,default=lambda v:v.item() if isinstance(v,np.generic) else str(v)))
