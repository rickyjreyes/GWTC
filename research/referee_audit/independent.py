"""Independent retrospective referee audit. Never modify registered inputs.
Run from any directory: python research/referee_audit/independent.py
Uses committed event-level point estimates and an independent wrapped-phase
quadrature; does not import historical fit/evaluation code.
"""
from pathlib import Path
import hashlib, json, math
import numpy as np
import pandas as pd
from scipy.special import logsumexp
from scipy.stats import norm, beta
from scipy.optimize import minimize
from sklearn.mixture import GaussianMixture
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent
V6 = ROOT / "validation/GWTC6_20261217"
F3 = json.loads((ROOT/"tables/gwtc_v3_frozen_unbinned_kde_mode.json").read_text())
F4 = json.loads((ROOT/"tables/gwtc_v4_frozen_structured_null.json").read_text())
K, A, PHI, Z = 9.7, .38534801946867075, 1.0982350914698238, 1.051624662201406
H = F3["selected_bandwidth"]
a, b = A*np.cos(PHI), A*np.sin(PHI)
SEED = 20261229
rng = np.random.default_rng(SEED)
TH = np.arange(256)*2*np.pi/256
C, S = np.cos(TH), np.sin(TH)
BASIS = np.array([C,S]).T
def mass_split():
    d = pd.read_csv(ROOT/"tables/gwtc_events_clean.csv")
    m = pd.read_csv(ROOT/"tables/gwtc_holdout_manifest.csv")
    d = d[d.is_primary_entry].merge(m[["event_name","split"]],left_on="commonName",right_on="event_name",validate="one_to_one")
    d = d[np.isfinite(d.M_chirp)&(d.M_chirp>0)]
    led = pd.read_csv(V6/"results/gwtc6_event_ledger.csv")
    names = json.loads((V6/"results/future_result_GWTC-6.0.json").read_text())["selected_events"]
    led = led[led.commonName.isin(names)&np.isfinite(led.M_chirp)&(led.M_chirp>0)]
    assert len(led)==67 and led.commonName.nunique()==67
    groups = [np.log(d[d.split==s].M_chirp.to_numpy()) for s in ["train","holdout"]]+[np.log(led.M_chirp.to_numpy())]
    assert [len(x) for x in groups]==[173,104,67]
    np.testing.assert_allclose(groups[0],F3["train_ell"],atol=1e-12)
    return groups
def phase_weights(k, centers, h):
    # Wrapped normal density evaluated by direct summation of periodic images.
    # For broad h, use Fourier expansion. Fourier truncation 96 harmonics,
    # at minimum k=.5,h=.098, omitted mass < 3e-5; use direct images for kh<.4.
    k = np.asarray(k)
    m=np.arange(1,97)
    om=k[:,None]*m
    mom=np.exp(1j*om[:,:,None]*centers).mean(axis=2)*np.exp(-.5*(om*h)**2)
    w=(1+2*np.real(mom@np.exp(-1j*m[:,None]*TH)))/len(TH)
    for i in np.where(k*h<0.4)[0]:
        delta=(TH[:,None]-k[i]*centers+np.pi)%(2*np.pi)-np.pi
        w[i]=np.exp(-.5*(delta/(k[i]*h))**2).mean(axis=1)
    w=np.maximum(w,1e-300)
    return w/w.sum(axis=1)[:,None]
def profile(grid, samples, centers, h, weights=None):
    w=phase_weights(grid,centers,h) if weights is None else weights
    l=np.asarray(grid)[:,None]*samples
    avg=np.stack((np.cos(l).mean(axis=1),np.sin(l).mean(axis=1)),axis=1)
    v=np.zeros_like(avg)
    for _ in range(22):
        e=np.log(w)+v@BASIS.T; p=np.exp(e-logsumexp(e,axis=1)[:,None])
        mean=p@BASIS
        sec=np.einsum('ij,jk,jl->ikl',p,BASIS,BASIS)
        cov=sec-np.einsum('ij,ik->ijk',mean,mean)+np.eye(2)*1e-10
        step=np.linalg.solve(cov,(avg-mean)[...,None])[...,0]
        v+=step/np.maximum(1,np.linalg.norm(step,axis=1)[:,None])
        v=np.clip(v,-3,3)
    val=2*len(samples)*(np.sum(v*avg,axis=1)-logsumexp(np.log(w)+v@BASIS.T,axis=1))
    return val,v,w
def stat(x,k=K,aa=a,bb=b,z=Z):
    return float(2*np.sum(aa*np.cos(k*x)+bb*np.sin(k*x)-np.log(z)))
def mc(x, sampler, n=20000):
    r=np.asarray(sampler(n*len(x))).reshape(n,len(x))
    v=2*np.sum(a*np.cos(K*r)+b*np.sin(K*r)-np.log(Z),axis=1)
    t=stat(x); c=int(np.count_nonzero(v>=t))
    return {"T":t,"hits":c,"n":n,"p":(c+1)/(n+1),"CI95":[float(beta.ppf(.025,c,n-c+1)) if c else 0.,float(beta.ppf(.975,c+1,n-c)) if c<n else 1.]}
def kde_log(x,centers,h):
    return logsumexp(-.5*((x[:,None]-centers)/h)**2,axis=1)-np.log(len(centers)*h*np.sqrt(2*np.pi))
def main():
    train,y5,y6=mass_split(); groups=[train,y5,y6]; labels=["Training","GWTC-5","GWTC-6"]
    results={"status":"RETROSPECTIVE; not new confirmation","seed":SEED,"counts":[len(x) for x in groups],"input_sha256":{str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in [ROOT/"tables/gwtc_events_clean.csv",ROOT/"tables/gwtc_holdout_manifest.csv",V6/"results/gwtc6_event_ledger.csv"]}}
    w=phase_weights([K],train,H)[0]
    z=float(w@np.exp(a*C+b*S))
    results["independent_normalizer"]={"Z":z,"archived":Z,"difference":z-Z}
    results["frozen_scores"]={l:stat(x) for l,x in zip(labels,groups)}
    # Exactly recreate historical RNG sequence without importing repository.
    original={}
    for label,x in zip(labels[1:],groups[1:]):
        rr=np.random.default_rng(20261014); vals=[]
        for _ in range(10000):
            sim=train[rr.integers(0,len(train),len(x))]+H*rr.standard_normal(len(x))
            vals.append(stat(sim))
        hits=int(np.sum(np.array(vals)>=stat(x)))
        original[label]={"hits":hits,"p":(hits+1)/10001,"one_sided_z":float(norm.isf((hits+1)/10001))}
    results["original_seed_reproduction"]=original
    grid=np.linspace(.5,40,160); fine=np.linspace(7,13,121)
    fig,axs=plt.subplots(3,3,figsize=(13,10),constrained_layout=True)
    profile_rows=[]; local={}
    amps=np.linspace(0,1,81); phases=np.linspace(-np.pi,np.pi,121)
    theta=np.stack(np.meshgrid(amps,phases,indexing="ij"),axis=-1)
    ab=np.stack((theta[...,0]*np.cos(theta[...,1]),theta[...,0]*np.sin(theta[...,1])),axis=-1).reshape(-1,2)
    exp_ab=np.exp(ab@BASIS.T)
    for i,(label,x) in enumerate(zip(labels,groups)):
        v,pars,_=profile(grid,x,train,H); fv,fp,fw=profile(fine,x,train,H)
        j=np.argmax(v); jj=np.argmax(fv)
        # contour likelihood conditional on baseline, profile over third parameter
        surfaces=[]
        for k,ww in zip(fine,fw):
            avg=np.array([np.cos(k*x).mean(),np.sin(k*x).mean()])
            logzr=np.log(exp_ab@ww)
            surfaces.append((2*len(x)*(ab@avg-logzr)).reshape(len(amps),len(phases)))
        surf=np.array(surfaces)
        for ax,xx,yy,zz,xname,yname in [(axs[i,0],fine,amps,surf.max(axis=2).T,"k","A"),(axs[i,1],fine,phases,np.maximum(surf.max(axis=1).T,0),"k","phase (rad)"),(axs[i,2],amps,phases,surf.max(axis=0).T,"A","phase (rad)")]:
            im=ax.contourf(xx,yy,zz,levels=20,cmap="viridis")
            if xname=="k": ax.axvline(K,color="white",ls="--",lw=1); ax.axvspan(9.5,10,alpha=.12,color="white")
            if xname=="k":
                ax.scatter(K,A if yname=="A" else PHI,marker="x",s=52,color="white",linewidths=1.5)
                ax.scatter(fine[jj],np.linalg.norm(fp[jj]) if yname=="A" else np.arctan2(fp[jj,1],fp[jj,0]),marker="o",s=18,facecolors="none",edgecolors="black")
            else:
                ax.scatter(A,PHI,marker="x",s=52,color="white",linewidths=1.5)
                ax.scatter(np.linalg.norm(fp[jj]),np.arctan2(fp[jj,1],fp[jj,0]),marker="o",s=18,facecolors="none",edgecolors="black")
            ax.set(xlabel=xname,ylabel=yname,title=label+" | descriptive profile")
            fig.colorbar(im,ax=ax,label="2 log LR")
        for k,t,p in zip(grid,v,pars): profile_rows.append([label,k,t,*p])
        region=fine[fv>=fv[jj]-3.841459]
        local[label]={"global_grid_k":float(grid[j]),"global_grid_T":float(v[j]),"local_k":float(fine[jj]),"local_T":float(fv[jj]),"local_A":float(np.linalg.norm(fp[jj])),"local_phi":float(np.arctan2(fp[jj,1],fp[jj,0])),"conditional_drop_3p84_region":[float(region.min()),float(region.max())],"region_not_calibrated_CI":True}
    fig.suptitle("Frozen parameters (white cross); local profile maximum (black circle)",fontsize=14)
    fig.savefig(OUT/"parameter_contours.png",dpi=145); plt.close(fig)
    pd.DataFrame(profile_rows,columns=["sample","k","T","a","b"]).to_csv(OUT/"profiles.csv",index=False)
    results["descriptive_profiles"]=local
    # Frequency and bandwidth sensitivity, score frozen phase/amplitude and
    # recompute normalizer for alternative baselines (not a prospective test).
    rows=[]
    for mult in [.5,.75,1,1.25,1.5,2,2.5]:
        h=F3["scott_bandwidth"]*mult
        v,p,_=profile(grid,train,train,h); j=np.argmax(v)
        zw=float(phase_weights([K],train,h)[0]@np.exp(a*C+b*S))
        rows.append({"multiplier":mult,"h":h,"training_k":float(grid[j]),"training_T":float(v[j]),"GWTC5_T_fixed":stat(y5,z=zw),"GWTC6_T_fixed":stat(y6,z=zw),"GWTC6_loglik_baseline":float(sum(kde_log(y6,train,h)))})
    pd.DataFrame(rows).to_csv(OUT/"bandwidth.csv",index=False)
    results["bandwidth"]=rows
    # Baseline comparison: fit training only, evaluate each holdout separately.
    # All baselines use the same log-mass measure, hence likelihoods comparable.
    base=[]
    def compare(name,logpdf,sampler,dimension):
        row={"model":name,"parameters":dimension}
        for l,x in zip(labels[1:],groups[1:]):
            row[l+"_loglik"]=float(sum(logpdf(x)))
            row[l+"_frozen_score_null"]=mc(x,sampler)
        base.append(row)
    compare("frozen KDE",lambda x:kde_log(x,train,H),lambda n:rng.choice(train,n)+H*rng.standard_normal(n),"173 centers; training bandwidth")
    for j in [1,2,3,4,5,6]:
        g=GaussianMixture(j,random_state=SEED,n_init=10,reg_covar=1e-4).fit(train[:,None])
        def sampler(n,g=g):
            ids=rng.choice(j,n,p=g.weights_)
            return g.means_[ids,0]+np.sqrt(g.covariances_[ids,0,0])*rng.standard_normal(n)
        compare(f"{j}-component lognormal mixture",lambda x,g=g:g.score_samples(x[:,None]),sampler,3*j-1)
    results["alternative_baselines"]=base
    # Bootstrap at fixed KDE to assess descriptive parameter stability.
    # Restricted k window, not a coverage-valid interval for global frequency.
    boot=[]
    bg=np.linspace(7,13,61)
    bw=phase_weights(bg,train,H)
    # use profile function with independent resampled samples; 100 replicates
    for label,x in zip(labels,groups):
        for i in range(100):
            xs=rng.choice(x,len(x),replace=True)
            v,p,_=profile(bg,xs,train,H,weights=bw); j=np.argmax(v)
            boot.append([label,i,bg[j],np.linalg.norm(p[j]),np.arctan2(p[j,1],p[j,0])])
    df=pd.DataFrame(boot,columns=["sample","rep","k","A","phi"])
    df.to_csv(OUT/"bootstrap.csv",index=False)
    results["bootstrap_conditional"]={l:{"k_quantiles":df[df["sample"]==l].k.quantile([.025,.5,.975]).tolist(),"in_nominal_band":float(df[df["sample"]==l].k.between(9.5,10).mean())} for l in labels}
    # Reconstruct Figure 2 together with actual observed training counts.
    v2=json.loads((ROOT/"tables/gwtc_frozen_mode.json").read_text())
    edges=np.array(v2["bin_edges"]); mid=(edges[1:]+edges[:-1])/2
    fig,ax=plt.subplots(figsize=(8,4.5),constrained_layout=True)
    ax.stairs(np.histogram(train,edges)[0],edges,label="173 training observations",color="#555555",fill=True,alpha=.25)
    ax.plot(mid,len(train)*np.array(v2["baseline_probabilities"]),label="Polynomial baseline")
    ax.plot(mid,len(train)*np.array(v2["residual_probabilities"]),label="Frozen residual")
    ax.set(xlabel="ln(source chirp mass / solar mass)",ylabel="Events per bin",title="Original Figure 2 was a probability model, not raw counts")
    ax.legend(); fig.savefig(OUT/"figure2_with_counts.png",dpi=145); plt.close(fig)
    # Binned diagnostic: compare training-only log-coordinate harmonic fit with
    # degree 3,5,7 baseline, varied bin numbers and origins. For unequal widths,
    # use a Poisson offset log(width); cap grid by maximum gap between centers.
    from scipy.special import xlogy
    def poiss(X,n,offset):
        def fun(w):
            eta=np.clip(offset+X@w,-50,50); mu=np.exp(eta)
            return float(np.sum(mu-n*eta)), X.T@(mu-n)
        r=minimize(fun,np.zeros(X.shape[1]),jac=True,method="L-BFGS-B",options={"maxiter":500,"ftol":1e-9})
        return r.fun,r.success
    binned=[]
    for mode in ["log","linear","quantile"]:
      for nbin in [20,30,40,50,60]:
        for shift in ([0,.5] if mode=="log" else [0]):
          if mode=="log":
            dx=np.ptp(train)/nbin
            ed=np.arange(train.min()-shift*dx,train.max()+dx*(1+1e-8),dx)
          elif mode=="linear": ed=np.log(np.linspace(np.exp(train.min()),np.exp(train.max()),nbin+1))
          else: ed=np.quantile(train,np.linspace(0,1,nbin+1))
          ed=np.unique(ed); ed[0]-=1e-10;ed[-1]+=1e-10
          count=np.histogram(train,ed)[0]; cen=(ed[1:]+ed[:-1])/2
          off=np.log(np.diff(ed)); x=(cen-cen.mean())/cen.std()
          kmax=min(40,np.pi/np.max(np.diff(cen)))
          kg=np.linspace(.5,kmax,80)
          for deg in [3,5,7]:
            X=np.vander(x,deg+1,increasing=True); ll0,ok=poiss(X,count,off)
            scores=[]; fails=0
            for k in kg:
                ll,success=poiss(np.column_stack([X,np.cos(k*cen),np.sin(k*cen)]),count,off)
                scores.append(2*(ll0-ll) if success else float("-inf"));fails+=not success
            j=np.argmax(scores)
            binned.append([mode,nbin,shift,deg,kmax,kg[j],scores[j],ok,fails])
    pd.DataFrame(binned,columns=["binning","requested_bins","shift","degree","max_k","best_k","T","baseline_converged","failed_fits"]).to_csv(OUT/"binning.csv",index=False)
    results["binning_summary"]={"rows":len(binned),"nominal_band_count":sum(9.5<=r[5]<=10 for r in binned),"failed_fit_count":sum(r[-1] for r in binned),"baseline_failures":sum(not r[-2] for r in binned)}
    (OUT/"results.json").write_text(json.dumps(results,indent=2,default=lambda v: v.item() if isinstance(v,np.generic) else str(v))+"\n")
if __name__=="__main__": main()
