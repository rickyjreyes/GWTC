"""Retrospective conditional parametric bootstrap for local frequency profile.
No modification to frozen parameters. Reference KDE treated as fixed.
Calibrate at each sample's local MLE (plug-in) and at original frozen model;
validate both cutoffs on fresh independent simulated catalogs. Local grid only.
"""
import argparse, json
from pathlib import Path
import numpy as np
from scipy.stats import beta, binom
from independent import mass_split, profile, phase_weights, H, K, a, b
GRID=np.linspace(7,13,121)
TH=np.arange(48)*2*np.pi/48
C,S=np.cos(TH),np.sin(TH)
# wrapped density Fourier terms: omitted tails negligible at k*h>=1.37
B=np.stack([C,S],axis=1)
M=np.stack([C,S,C*C,C*S,S*S],axis=1)
def weights(centers):
    m=np.arange(1,17)
    om=GRID[:,None]*m
    mom=np.exp(1j*om[:,:,None]*centers).mean(axis=2)*np.exp(-.5*(om*H)**2)
    w=(1+2*np.real(mom@np.exp(-1j*m[:,None]*TH)))/len(TH)
    assert np.all(w>0)
    return w/w.sum(axis=1,keepdims=True)
def batch_prof(x,w):
    n=x.shape[1]
    t=x[:,None,:]*GRID[None,:,None]
    u=np.cos(t).mean(axis=2); v=np.sin(t).mean(axis=2)
    aa=np.zeros_like(u); bb=np.zeros_like(v)
    flatw=np.log(w)[None,:,:]
    for it in range(12):
        z=flatw+aa[:,:,None]*C+bb[:,:,None]*S
        zmax=z.max(axis=2,keepdims=True)
        p=np.exp(z-zmax); p/=p.sum(axis=2,keepdims=True)
        mc,ms,mcc,mcs,mss=np.moveaxis(p@M,-1,0)
        cc=mcc-mc*mc+1e-12; ss=mss-ms*ms+1e-12; cs=mcs-mc*ms
        d=cc*ss-cs*cs
        da=(ss*(u-mc)-cs*(v-ms))/d
        db=(cc*(v-ms)-cs*(u-mc))/d
        scale=np.maximum(1,np.hypot(da,db))
        aa=np.clip(aa+da/scale,-3,3);bb=np.clip(bb+db/scale,-3,3)
        if np.max(np.hypot(da,db))<1e-9: break
    z=flatw+aa[:,:,None]*C+bb[:,:,None]*S
    mm=z.max(axis=2)
    lz=mm+np.log(np.exp(z-mm[:,:,None]).sum(axis=2))
    return 2*n*(aa*u+bb*v-lz), np.stack((aa,bb),axis=2)
def simulate(rng,centers,n,nsim,k,aa,bb):
    count=n*nsim; out=[]; size=0
    while size<count:
        m=int((count-size)*2.6)+100
        x=rng.choice(centers,m)+H*rng.standard_normal(m)
        prob=np.exp(aa*np.cos(k*x)+bb*np.sin(k*x)-np.hypot(aa,bb))
        keep=x[rng.random(m)<prob];out.append(keep);size+=len(keep)
    return np.concatenate(out)[:count].reshape(nsim,n)
def get_deltas(rng,centers,n,nsim,j,aa,bb,w):
    x=simulate(rng,centers,n,nsim,GRID[j],aa,bb)
    out=[]
    for i in range(0,len(x),48):
        v,_=batch_prof(x[i:i+48],w)
        out.extend(v.max(axis=1)-v[:,j])
    return np.array(out)
def coverage(d,c):
    hits=int(np.count_nonzero(d<=c)); n=len(d)
    return {'hits':hits,'n':n,'fraction':hits/n,'binomial_CP95':[float(beta.ppf(.025,hits,n-hits+1)) if hits else 0.,float(beta.ppf(.975,hits+1,n-hits)) if hits<n else 1.]}
def region(v,c):
    inds=np.where(v.max()-v<=c)[0]
    return [[float(GRID[z[0]]),float(GRID[z[-1]])] for z in np.split(inds,np.where(np.diff(inds)>1)[0]+1) if len(z)]
def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--method', choices=['empirical','conservative'], default='conservative'); args=ap.parse_args()
    groups=mass_split(); centers=groups[0]; w=weights(centers)
    rng=np.random.default_rng(2026122907)
    out={'scope':'retrospective conditional local-grid plug-in bootstrap; fixed archived KDE, point-estimate masses, not unconditional or global confidence coverage','grid':[7,13,.05],'calibration_n':2500,'validation_n':2500,'seed':2026122907,'results':{}}
    for label,x in zip(['GWTC-4 training','GWTC-5','GWTC-6'],groups):
        vv,pp=batch_prof(x[None,:],w); v=vv[0]; p=pp[0]; j=int(np.argmax(v))
        old,_,_=profile(GRID,x,centers,H)
        np.testing.assert_allclose(v,old,atol=1e-7)
        print(label,'observed matched',GRID[j],flush=True)
        jf=int(np.argmin(abs(GRID-K)))
        row={'n':len(x),'local_hat':float(GRID[j]),'nominal_region':region(v,3.841459),'observed_D_at_frozen_k':float(v.max()-v[jf]),'scenarios':{}}
        dval={}
        for scenario,ix,aa,bb in [('local_MLE',j,*p[j]),('frozen',jf,a,b)]:
            tr=get_deltas(rng,centers,len(x),2500,ix,aa,bb,w)
            rank=(int(binom.ppf(.99,len(tr),.95))+1 if args.method=='conservative' else int(np.ceil(.95*(len(tr)+1))))
            crit=float(np.sort(tr)[rank-1])
            val=get_deltas(rng,centers,len(x),2500,ix,aa,bb,w)
            row['scenarios'][scenario]={'true_k':float(GRID[ix]),'a':float(aa),'b':float(bb),'critical95':crit,'validation_nominal':coverage(val,3.841459),'validation_own_cutoff':coverage(val,crit),'observed_region_using_cutoff':region(v,crit)}
            if args.method=='conservative':
                row['scenarios'][scenario]['calibration_order_rank']=rank
                row['scenarios'][scenario]['calibration_tolerance_confidence']=.99
            dval[scenario]=val
            print(scenario,'cutoff',crit,'coverage',row['scenarios'][scenario]['validation_own_cutoff'],'region',region(v,crit),flush=True)
        for scenario,r in row['scenarios'].items():
            r['validation_cross_cutoff']={s:coverage(d,r['critical95']) for s,d in dval.items()}
        if args.method=='conservative':
            joint=max(r['critical95'] for r in row['scenarios'].values())
            row['conservative_two_scenario_cutoff']=joint
            row['conservative_two_scenario_region']=region(v,joint)
            row['conservative_validation']={s:coverage(d,joint) for s,d in dval.items()}
        out['results'][label]=row
        Path(__file__).with_name('frequency_calibration_conservative.json' if args.method=='conservative' else 'frequency_calibration.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__': main()
