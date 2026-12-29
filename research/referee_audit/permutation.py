"""Illustrative simulation of weighted residual permutation calibration.
Synthetic only, not a recreation of historical GWTC measurement errors.
All maximum-over-grid tests use identical bases and frequency grids.
"""
from pathlib import Path
import json
import numpy as np
from scipy.stats import beta
OUT=Path(__file__).resolve().parent
rng=np.random.default_rng(20261229)
x=np.linspace(-2,2,80); k=np.linspace(.5,20,80)
X=np.vander(x,4,increasing=True)
def experiment(name,sigma,correlation=0):
    w=1/sigma**2
    Q=np.linalg.qr(X/sigma[:,None])[0]
    M=np.eye(len(x))-Q@Q.T
    U=[]
    for f in k:
        h=np.column_stack([np.cos(f*x),np.sin(f*x)])/sigma[:,None]
        U.append(np.linalg.qr(M@h)[0])
    U=np.stack(U).transpose(1,0,2).reshape(len(x),-1)
    def t(y):
        score=(y/sigma)@U
        return np.max((score.reshape(len(y),len(k),2)**2).sum(axis=2),axis=1)
    def draw(n):
        rr=rng.standard_normal((n,len(x)))
        if correlation:
            for i in range(1,len(x)):
                rr[:,i]=correlation*rr[:,i-1]+np.sqrt(1-correlation**2)*rr[:,i]
        return rr*sigma
    # Oracle uses the known synthetic DGP. Covariance in the weighted
    # residual permutation need not match it.
    oracle=t(draw(20000)); rows=[]
    for amp in [0,.5]:
        reject=[0,0,0]
        for i in range(300):
            y=draw(1)[0]+amp*np.cos(9.7*x)
            obs=t(y[None,:])[0]
            res=(M@(y/sigma))*sigma
            fit=y-res
            ids=np.argsort(rng.random((499,len(x))),axis=1)
            naive=t(fit+res[ids])
            standardized=t(fit+sigma*(res/sigma)[ids])
            p=[(1+np.sum(v>=obs))/(1+len(v)) for v in [naive,standardized,oracle]]
            reject+=np.array(p)<.05
        rows.append({"injected_amplitude":amp,"trials":300,"rejection_rates":dict(zip(["raw_residual_permutation","standardized_permutation","known_DGP_parametric"],(np.array(reject)/300).tolist()))})
    return {"scenario":name,"outcomes":rows}
results=[experiment("iid equal variance",np.ones_like(x)),experiment("independent heterogeneous variance",np.exp(x)),experiment("correlated heterogeneous variance",np.exp(x),.65)]
(OUT/"permutation_results.json").write_text(json.dumps(results,indent=2)+"\n")
print(json.dumps(results,indent=2))
