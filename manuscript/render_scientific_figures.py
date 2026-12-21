"""Publication-only redraws from frozen GWTC inputs. No sampling or model fitting.

Run from any directory: python manuscript/render_scientific_figures.py.
The likelihood grids, display smoothing and rounded-convolution bands are
illustrative renderings; they do not feed the registered decision.
"""
from pathlib import Path
import sys
import hashlib
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.colors import TwoSlopeNorm, Normalize
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter, NullFormatter
from scipy.ndimage import gaussian_filter1d
from scipy.special import iv
from scipy.stats import norm

M = Path(__file__).resolve().parent
R = M.parent
OUT = M / "figures"
sys.path.insert(0, str(R / "validation/GWTC7"))
from calibration import C, F, V, k, a, b, A, Z, h, scores, law, tail
from run import verify, history

PIN = "aced671f0e678243fd89f596cc5acdb83179ba801282182d8a9c7c44f5bf3b48"
verify(PIN)
phi = np.arctan2(b, a)
period = 2*np.pi/k
ratio = np.exp(period)
crests = np.exp((phi + 2*np.pi*np.arange(0, 9))/k)
teal, blue, orange, ink, gray = "#007c75", "#325e9c", "#c65c24", "#14283c", "#7a8795"
colors = [gray, blue, orange]
cmap = matplotlib.colormaps["RdBu_r"]
plt.rcParams.update({"font.family":"DejaVu Sans", "font.size":9.2, "axes.labelsize":9.4,
    "axes.titlesize":11, "axes.titleweight":"medium", "axes.spines.top":False,
    "axes.spines.right":False, "axes.edgecolor":"#9aa4ae", "axes.labelcolor":ink,
    "xtick.color":ink, "ytick.color":ink, "text.color":ink, "pdf.fonttype":42,
    "savefig.facecolor":"white", "figure.facecolor":"white", "legend.frameon":False,
    "legend.fontsize":8.3, "mathtext.fontset":"dejavusans"})
def read(p): return json.loads(p.read_text())
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def save(fig, name):
    fig.savefig(OUT/(name+".pdf"), bbox_inches="tight", pad_inches=.08,
                metadata={"Title":name,"Creator":"GWTC manuscript figure renderer"})
    plt.close(fig)
def ticks(ax, vals):
    ax.set_xticks(vals)
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v,p: f"{v:g}"))
    ax.xaxis.set_minor_formatter(NullFormatter())
def density(x, centers, bw):
    return np.exp(-.5*((x[:,None]-centers[None,:])/bw)**2).mean(axis=1)/(bw*np.sqrt(2*np.pi))
def wave(x): return np.exp(A*np.cos(k*x-phi))/Z
def crestlines(ax, low, high):
    for c in crests[(crests>=low)&(crests<=high)]: ax.axvline(c, color=teal, lw=.6, alpha=.5)
def panel(ax, lab): ax.text(-.08,1.035,lab,transform=ax.transAxes,fontsize=10,weight="bold")

split=pd.read_csv(F/"gwtc_holdout_manifest.csv")
hist=pd.read_csv(F/"gwtc_events_clean.csv")
hist=hist[hist.is_primary_entry].set_index("commonName",verify_integrity=True)
def cohort(label):
    d=hist.loc[split.loc[split.split==label,"event_name"]]
    return d[np.isfinite(d.M_chirp)&(d.M_chirp>0)].copy()
train, five = cohort("train"), cohort("holdout")
sixj=read(V/"results/gwtc6_included_events.json")
six=pd.DataFrame({"M_chirp":sixj["M_chirp"]},index=sixj["names"])
np.testing.assert_allclose(np.sort(np.log(train.M_chirp)),np.sort(C),atol=1e-12,rtol=0)
assert [len(x) for x in (train,five,six)]==[173,104,67]
assert len(set(train.index)|set(five.index)|set(six.index))==344
np.testing.assert_allclose(np.sort(np.r_[scores(five.M_chirp),scores(six.M_chirp)]),np.sort(history()),atol=1e-10)
audit=read(OUT/"accumulation_source.json")
supp=read(V/"results/supplementary_GWTC-6.0.json")
pfit=supp["phase_agreement_descriptive"]
fig_receipt={"model":{"k":k,"A":A,"phi":phi,"Z":Z,"h":h,"ratio":ratio,"crests":crests[:8].tolist()},
         "frozen_manifest":PIN,"n":[len(train),len(five),len(six)]}

# Posterior curtain: each event's archived log-mass draws; smooth for display.
pepath=V/"results/gwtc6_pe_chirp_mass_source.npz"
pe=np.load(pepath)
receipts=read(V/"results/gwtc6_pe_chirp_mass_source.receipts.json")
assert set(pe.files)==set(six.index)=={d["event"] for d in receipts if d["status"]=="OK"}
assert all(len(pe[d["event"]])==d["n_samples"] for d in receipts)
names=sorted(six.index)
edges=np.linspace(np.log(1.5),np.log(140),520)
lx=(edges[1:]+edges[:-1])/2
fig,ax=plt.subplots(figsize=(7.0,6.0))
for i,name in enumerate(names):
    x=np.log(pe[name]); assert np.isfinite(x).all()
    counts,_=np.histogram(x,bins=edges)
    q=gaussian_filter1d(counts.astype(float),.025/(edges[1]-edges[0]))
    q=q/q.max()*2.4 # per-event height normalization only
    color=cmap(TwoSlopeNorm(vmin=-1,vcenter=0,vmax=1)(np.cos(k*x-phi).mean()))
    y=len(names)-i
    ax.axhline(y,color="#c2cad1",lw=.25,alpha=.55)
    ax.fill_between(np.exp(lx),y,y+q,where=q>.018,color=color,alpha=.64,linewidth=0)
    ax.plot(np.exp(lx),np.where(q>.018,y+q,np.nan),color=color,lw=.75)
    ax.plot(six.loc[name,"M_chirp"],y,marker="|",ms=3,color=ink,alpha=.7)
crestlines(ax,1.5,140)
for c in crests[(crests>1.5)&(crests<140)]: ax.text(c,71,f"{c:.3g}",ha="center",color=teal,fontsize=8)
ax.set(xscale="log",xlim=(1.5,140),ylim=(.5,73),xlabel=r"Source-frame chirp mass $M_c$ ($M_\odot$)",ylabel="Event order (earliest at top)")
ticks(ax,[2,3,5,10,20,30,50,100])
ax.set_yticks([1,17,34,51,67],["67","51","34","17","1"])
cb=fig.colorbar(matplotlib.cm.ScalarMappable(norm=Normalize(-1,1),cmap=cmap),ax=ax,
                location="right",shrink=.45,pad=.03,ticks=[-1,0,1])
cb.set_label(r"Posterior mean $\cos(kx-\phi)$")
cb.solids.set_rasterized(False)
fig.subplots_adjust(left=.14,right=.88,bottom=.12,top=.94)
save(fig,"gwtc_posterior_curtain")
fig_receipt["posterior"]={"file":str(pepath.relative_to(R)),"sha256":sha(pepath),"sample_count":sum(len(pe[n]) for n in names),"display_sigma_log_mass":.025,"max_ridge_height":2.4}

# Coordinate warp: observed/baseline density ratio with common display smoothing.
# The warp changes the horizontal placement only, hence no change in density ratio.
x=np.linspace(np.log(.6),np.log(200),3000)
dx=x[1]-x[0]
q0=density(x,C,h)
display_h=.075
q0s=gaussian_filter1d(q0,display_h/dx)
q1s=gaussian_filter1d(q0*wave(x),display_h/dx)
obs=density(x,np.log(np.r_[five.M_chirp,six.M_chirp]),display_h)
cut=(np.exp(x)>=5)&(np.exp(x)<=72)
mass=np.exp(x[cut]); observed=obs[cut]/q0s[cut]; model=q1s[cut]/q0s[cut]
# Vector ribbon mesh using an oblique projection. Front is log, back is linear.
fig,(ax,bx)=plt.subplots(2,1,figsize=(7.0,5.7),gridspec_kw={"height_ratios":[1.45,1]})
lin=(mass-mass[0])/(mass[-1]-mass[0])
log=np.log(mass/mass[0])/np.log(mass[-1]/mass[0])
xx=np.linspace(0,1,18)
# Box-Cox interpolation between logarithmic and linear positions.
def warp(t,m):
    z=m/mass[0]; end=mass[-1]/mass[0]
    return np.log(z)/np.log(end) if t==0 else np.expm1(t*np.log(z))/np.expm1(t*np.log(end))
def project(t,ms,ys):
    return np.array([warp(t,ms)*.92+.23*t, .16*t+.28*ys]).T
stride=5
polys=[]; cols=[]
for t0,t1 in reversed(list(zip(xx[:-1],xx[1:]))):
    ms=mass[::stride]; ys=observed[::stride]
    p0=project(t0,ms,ys); p1=project(t1,ms,ys)
    for j in range(len(ms)-1):
        polys.append([p0[j],p0[j+1],p1[j+1],p1[j]])
        cols.append(cmap(TwoSlopeNorm(vmin=0,vcenter=1,vmax=max(2.8,observed.max()))((ys[j]+ys[j+1])/2)))
ax.add_collection(PolyCollection(polys,facecolors=cols,edgecolors="face",linewidth=.2,alpha=.92))
for t in [0,1]:
    pts=project(t,mass,observed); ax.plot(*pts.T,color=ink,lw=.9)
    floor=project(t,mass,np.ones_like(mass)); ax.plot(*floor.T,color="#9aa4ae",lw=.7,ls=":")
for c in crests[(crests>=5)&(crests<=72)]:
    y=np.interp(c,mass,observed)
    pts=np.array([project(t,c,y) for t in xx]); ax.plot(*pts.T,color=teal,lw=1.15)
    pt=project(0,c,y); ax.text(pt[0],pt[1]+.025,f"{c:.3g}",color=teal,fontsize=8,ha="center")
ax.text(.23,.16,"Linear mass",ha="left",va="top",fontsize=9)
ax.text(.02,-.015,"Logarithmic mass",ha="left",va="top",fontsize=9)
ax.set(xlim=(-.04,1.23),ylim=(-.08,max(.98,observed.max()*.28+.2))); ax.axis("off")
panel(ax,"a")
bx.axhline(1,color=gray,lw=.8,ls=":")
crestlines(bx,5,72)
bx.plot(mass,observed,color=orange,lw=1.8,label="GWTC-5 + GWTC-6 (171 events)")
bx.plot(mass,model,color=teal,lw=1.6,label="Frozen model")
bx.set(xscale="log",xlim=(5,72),ylim=(0,max(3.1,observed.max()+.15)),xlabel=r"Source-frame chirp mass ($M_\odot$)",ylabel="Density / baseline")
ticks(bx,[5,7,10,14,20,30,40,50,70])
bx.legend(loc="upper right",fontsize=8)
panel(bx,"b")
fig.subplots_adjust(hspace=.3,left=.13,right=.97,bottom=.12,top=.95)
save(fig,"gwtc_chirp_to_wave")
fig_receipt["warp"]={"display_bandwidth":display_h,"display_mass_range":[5,72],"warp":"Box-Cox, rescaled endpoints","no_simulated_bands":True}

# Three likelihood surfaces: compute normalizer by the Fourier identity for the
# Gaussian KDE and evaluate T at a plotting grid. No optimizer or new test.
def normalizer(aa,bb):
    rad=np.hypot(aa,bb); phase=np.arctan2(bb,aa)
    result=iv(0,rad)
    for j in range(1,10):
        moment=np.exp(1j*j*k*C).mean()*np.exp(-.5*(j*k*h)**2)
        result += 2*iv(j,rad)*(moment*np.exp(-1j*j*phase)).real
    return result
assert abs(normalizer(a,b)-Z)<1e-8
vals=np.linspace(-.56,.84,91); aa,bb=np.meshgrid(vals,vals)
zz=np.log(normalizer(aa,bb))
surfaces=[]
for label,d in [("Training",train),("GWTC-5",five),("GWTC-6",six)]:
    x=np.log(d.M_chirp.to_numpy())
    u=np.cos(k*x).sum(); v=np.sin(k*x).sum()
    T=2*(aa*u+bb*v-len(x)*zz)
    Tf=scores(d.M_chirp).sum()
    # At the same point, the plotted grid formula matches the archived score.
    assert abs(2*(a*u+b*v-len(x)*np.log(normalizer(a,b)))-Tf)<4e-6
    surfaces.append((label,T,Tf,len(x)))
fig=plt.figure(figsize=(7.,7.5))
# Shared-coordinate stacked top-down likelihood surfaces are a readable vector
# equivalent of the needle; a vertical common-a guide spans the panels.
gs=fig.add_gridspec(3,2,width_ratios=[1.1,1],hspace=.31,wspace=.23)
for i,(label,T,Tf,n) in enumerate(reversed(surfaces)):
    ax=fig.add_subplot(gs[i,0])
    peak=float(T.max())
    levels=np.linspace(-12,peak,15)
    ax.contourf(aa,bb,T,levels=levels,cmap="Blues",extend="min",alpha=.85)
    ax.contour(aa,bb,T,levels=[0],colors=[gray],linewidths=.8)
    ax.contour(aa,bb,T,levels=[peak-2.30],colors=[orange],linewidths=1.2)
    ax.axvline(a,color=teal,lw=.9,ls="--")
    ax.plot(a,b,"o",color=teal,markeredgecolor="white",ms=6,zorder=5)
    if label=="GWTC-6":
        ax.plot(pfit["a"],pfit["b"],"^",color=orange,markeredgecolor="white",ms=6,zorder=5)
    ax.set(xlim=(vals[0],vals[-1]),ylim=(vals[0],vals[-1]),aspect="equal",ylabel="$b$",xlabel="$a$" if i==2 else "")
    ax.set_xticks([-.5,0,.5]); ax.set_yticks([-.5,0,.5])
    ax.set_title(f"{label}, $N={n}$",loc="left",pad=3)
    bx=fig.add_subplot(gs[i,1]); bx.axis("off")
    role={"Training":"Model fit","GWTC-5":"Historical holdout","GWTC-6":"Prospective test"}[label]
    bx.text(0,.84,role,fontsize=10,color=gray)
    bx.text(0,.60,rf"$T_{{\rm frozen}}={Tf:.2f}$",fontsize=16)
    if label=="GWTC-6":
        bx.text(0,.32,rf"Fitted $\phi={pfit['phase']:.3f}$ rad",fontsize=9.5)
        bx.text(0,.15,r"Frozen $\phi=1.098$ rad",fontsize=9.5,color=teal)
        bx.text(0,-.02,r"95% bootstrap $\Delta\phi$: $[-0.98,0.85]$",fontsize=8.5)
    elif label=="Training": bx.text(0,.27,"Frozen coefficients selected here.",fontsize=9)
    else: bx.text(0,.27,"Inspected before V4 freeze.",fontsize=9)
fig.legend(handles=[Line2D([0],[0],marker="o",color=teal,ls="--",label="Frozen coefficient pair"),
                 Line2D([0],[0],marker="^",color=orange,ls="",label="Archived GWTC-6 refit"),
                 Line2D([0],[0],color=orange,label=r"Grid maximum $-2.30$"),
                 Line2D([0],[0],color=gray,label="$T=0$")],loc="lower center",ncol=2,bbox_to_anchor=(.51,.00),fontsize=8.4)
fig.subplots_adjust(left=.12,right=.97,top=.95,bottom=.105)
save(fig,"gwtc_three_catalogs")
fig_receipt["surfaces"]={"coefficient_grid":[float(vals[0]),float(vals[-1]),len(vals)],"fourier_normalizer_at_frozen":float(normalizer(a,b)),"archived_Z":Z,"contour":"grid maximum minus 2.30; approximate likelihood contour, not exact coverage"}

# Event accumulation: exact frozen score, sorted by catalog and event time.
groups=[]
for rec in audit["ledger"][:5]:
    rows=train[train.catalog_version==rec["catalog"]].sort_values("GPS")
    groups.append(rows)
groups += [five.sort_values("GPS"),six.sort_index()]
for rows,rec in zip(groups,audit["ledger"]):
    assert len(rows)==rec["n"]
    np.testing.assert_allclose(scores(rows.M_chirp).sum(),rec["T"],atol=1e-8)
sc=np.concatenate([scores(rows.M_chirp) for rows in groups])
cum=np.r_[0,sc.cumsum()]; bounds=np.r_[0,np.cumsum([len(g) for g in groups])]
assert abs(cum[-1]-audit["frozen_reference"]["T"])<1e-8
def quantile(L,p):
    top,step,cdf=L
    return top-step*np.searchsorted(cdf,p)
ns=np.unique(np.r_[0,1,np.arange(5,345,10),bounds])
qd=np.zeros((len(ns),6))
for j,n in enumerate(ns):
    if not n: continue
    L=law(int(n),4096)
    qd[j]=[quantile(L,p) for p in [.975,.5,.025,norm.sf(3),norm.sf(4),norm.sf(5)]]
fig,(ax,bx)=plt.subplots(2,1,figsize=(7.0,5.6),gridspec_kw={"height_ratios":[2.5,1]})
ax.fill_between(ns,qd[:,0],qd[:,2],color="#dce7f2",label="Central 95% fixed-KDE interval")
ax.plot(ns,qd[:,1],color=blue,lw=.9,ls=":")
for j,level in enumerate([3,4,5],3):
    ax.plot(ns,qd[:,j],color=gray,lw=.85,ls=["--","-.",":"][j-3])
    ax.text(347,qd[-1,j],f"{level}σ",va="center",fontsize=8,color=gray)
for lo,hi,color in [(0,173,gray),(173,277,blue),(277,344,orange)]:
    ax.plot(np.arange(lo,hi+1),cum[lo:hi+1],color=color,lw=1.5)
for bnd in bounds[1:-1]: ax.axvline(bnd,color="#b8c0c9",lw=.6)
ax.axhline(0,color=gray,lw=.6)
for lo,hi,label,color in [(0,173,"Training (173)",gray),(173,277,"Historical (104)",blue),(277,344,"Prospective (67)",orange)]:
    ax.text((lo+hi)/2,1.013,label,transform=ax.get_xaxis_transform(),ha="center",color=color,fontsize=8.2)
ax.plot(344,cum[-1],"o",color=orange,ms=4)
ax.set(xlim=(0,367),ylabel=r"Cumulative $2\log\mathrm{LR}$",xlabel="Events in catalog order")
ax.legend(loc="lower left",fontsize=8)
panel(ax,"a")
labs=["Fixed reference","A: fixed $k,h$","B: reselect $h$","GWTC-6 only"]
z=[audit["frozen_reference"]["z"],audit["conditional"]["A"]["z"],audit["conditional"]["B"]["z"],read(R/"validation/GWTC7/REPRODUCTION.json")[1]["fft"]["z"]]
bx.barh(np.arange(4),z,color=[gray,blue,blue,orange],height=.56)
bx.set_yticks(np.arange(4),labs); bx.invert_yaxis(); bx.axvline(5,color=gray,ls="--",lw=.9)
for i,v in enumerate(z): bx.text(v+.15,i,f"{v:.3f}σ",va="center",fontsize=8.5)
# Approximate importance-sampling MC intervals (A/B only).
for i,tier in [(1,"A"),(2,"B")]:
    interval=audit["conditional"][tier]["zCI"]; bx.errorbar(z[i],i,xerr=[[z[i]-interval[0]],[interval[1]-z[i]]],color=ink,fmt="none",capsize=2,lw=.8)
bx.set(xlim=(0,6.15),xlabel="One-sided Gaussian equivalent")
bx.tick_params(axis="y",length=0)
panel(bx,"b")
fig.subplots_adjust(left=.24,right=.95,top=.9,bottom=.11,hspace=.53)
save(fig,"gwtc_accumulation")
fig_receipt["accumulation"]={"N":len(sc),"T":float(cum[-1]),"subset_T":[float(np.sum(sc[i:j])) for i,j in zip(bounds[:-1],bounds[1:])],"grid":4096}

# Helix: one revolution per log interval; event markers at their actual x.
fig=plt.figure(figsize=(6.8,5.5))
ax=fig.add_subplot(121,projection="3d")
x=np.linspace(np.log(1.5),np.log(140),1400)
theta=k*x-phi
ax.plot(np.cos(theta),np.sin(theta),x,lw=1.5,color=teal)
for rows,color,label in zip([train,five,six],colors,["Training","GWTC-5","GWTC-6"]):
    xm=np.log(rows.M_chirp.to_numpy()); tm=k*xm-phi
    ax.scatter(np.cos(tm),np.sin(tm),xm,s=9,color=color,alpha=.75,depthshade=False,label=label)
cl=crests[(crests>1.5)&(crests<140)]
ax.plot([1,1],[0,0],[x.min(),x.max()],lw=1,color=teal,alpha=.5)
ax.scatter(np.ones(len(cl)),np.zeros(len(cl)),np.log(cl),s=19,color=teal,depthshade=False)
ax.set(xlim=(-1.1,1.1),ylim=(-1.1,1.1),zlim=(x.min(),x.max()),xticks=[],yticks=[],zticks=np.log(cl),zticklabels=[f"{c:.3g}" for c in cl])
ax.set_zlabel("")
ax.set_title("Log-mass helix", pad=6)
ax.set_box_aspect([1,1,2.2]); ax.view_init(15,-55)
ax.grid(False)
for axis in [ax.xaxis,ax.yaxis,ax.zaxis]:
    axis.pane.set_visible(False); axis.line.set_color("#bbc2c9")
bx=fig.add_subplot(122,projection="polar")
angle=np.linspace(0,2*np.pi,361)
# The circular PDF of phase under the frozen KDE, normalized to unit integral.
base=np.ones_like(angle)/(2*np.pi)
for j in range(1,10):
    mom=np.exp(1j*j*(k*C-phi)).mean()*np.exp(-.5*(j*k*h)**2)
    base += (mom*np.exp(-1j*j*angle)).real/np.pi
alt=base*np.exp(A*np.cos(angle))/Z
bx.plot(angle,2*np.pi*base,color=gray,ls="--",lw=1.1,label="Frozen KDE")
bx.plot(angle,2*np.pi*alt,color=teal,lw=1.6,label="Frozen tilt")
# Display empirical folded event directions as a rug only.
for rows,color,r in [(five,blue,1.68),(six,orange,1.83)]:
    th=(k*np.log(rows.M_chirp)-phi)%(2*np.pi)
    bx.scatter(th,np.full(len(th),r),s=7,alpha=.6,color=color)
bx.set_theta_zero_location("N"); bx.set_theta_direction(-1)
bx.set_xticks([0,np.pi/2,np.pi,3*np.pi/2],["Crest",r"$\pi/2$","Trough",r"$3\pi/2$"])
bx.set_yticks([.5,1,1.5]); bx.set_ylim(0,1.95)
bx.set_title("Phase projection",pad=18)
fig.legend(handles=[Line2D([0],[0],marker="o",color=gray,ls="",label="Training"),Line2D([0],[0],marker="o",color=blue,ls="",label="GWTC-5"),Line2D([0],[0],marker="o",color=orange,ls="",label="GWTC-6"),Line2D([0],[0],color=gray,ls="--",label="Frozen KDE"),Line2D([0],[0],color=teal,label="Frozen tilt")],loc="lower center",ncol=3,fontsize=8.1,bbox_to_anchor=(.5,.02))
fig.subplots_adjust(left=.02,right=.95,top=.92,bottom=.2,wspace=.36)
save(fig,"gwtc_helix")
fig_receipt["helix"]={"one_turn_log_mass":period,"mass_ratio":ratio,"phase_projection":"wrapped KDE and tilted density; evaluation event rugs"}

# Forecast: existing registered law at displayed sample sizes. No observations
# beyond the GWTC-6 reference point. Curves are pointwise quantiles, not paths.
ns=np.unique(np.r_[0,np.arange(10,501,20),50,67,104,150,200,300,400,500])
forecast=[]; probs=[]
atten=2.313/5.5019
for n in ns:
    if not n:
        forecast.append([0]*9); continue
    L=law(int(n),4096)
    W=law(int(n),4096,1)
    weak=law(int(n),4096,atten)
    # q rounded-grid upper tail at <= alpha; explicit positive T as in protocol.
    top,step,cdf=L
    passcrit=max(np.nextafter(0.,1.),top-step*(np.searchsorted(cdf,.05)-1))
    zcrit=[top-step*(np.searchsorted(cdf,norm.sf(j))-1) for j in [3,5]]
    forecast.append([quantile(L,p) for p in [.975,.5,.025]]+[quantile(W,p) for p in [.975,.5,.025]]+[passcrit,*zcrit])
    if n in [50,67,104,150,200,300,400,500]:
        probs.append({"N":int(n),"pass":[tail(D,passcrit)*100 for D in [W,weak]],
                      "3sigma":[tail(D,zcrit[0])*100 for D in [W,weak]],"5sigma":[tail(D,zcrit[1])*100 for D in [W,weak]]})
f=np.array(forecast)
assert abs(next(p for p in probs if p["N"]==67)["3sigma"][0]-20.3)<.15
assert abs(next(p for p in probs if p["N"]==104)["5sigma"][0]-.996)<.03
fig,(ax,bx)=plt.subplots(2,1,figsize=(7.0,5.5),gridspec_kw={"height_ratios":[1.55,1]})
ax.fill_between(ns,f[:,0],f[:,2],color="#dce7f2",alpha=.95,label="Frozen KDE: central 95%")
ax.fill_between(ns,f[:,3],f[:,5],color="#bde3d9",alpha=.78,label="Frozen alternative: central 95%")
ax.plot(ns,f[:,1],color=blue,lw=1.2); ax.plot(ns,f[:,4],color=teal,lw=1.4)
ax.plot(ns,f[:,6],color=ink,ls="--",lw=1,label=r"Pass boundary ($T>0$, $p<0.05$)")
ax.plot(ns,f[:,7],color=gray,ls="-.",lw=.9,label=r"$3\sigma$ threshold")
ax.plot(ns,f[:,8],color=gray,ls=":",lw=1,label=r"$5\sigma$ threshold")
ax.plot(67,scores(six.M_chirp).sum(),"o",ms=5,color=orange,label="GWTC-6 reference")
ax.set(xlim=(0,500),ylabel=r"New-catalog $2\log\mathrm{LR}$",xlabel="New eligible events")
ax.legend(loc="upper left",ncol=2,fontsize=7.4)
panel(ax,"a")
nn=[p["N"] for p in probs]
for key,color,label in [("pass",teal,"Pass"),("3sigma",blue,"3σ"),("5sigma",orange,"5σ")]:
    for idx,ls in [(0,"-"),(1,"--")]:
        bx.plot(nn,[p[key][idx] for p in probs],ls=ls,color=color,marker="o",ms=2.8,lw=1.3,label=label if idx==0 else None)
bx.set(xlim=(0,500),ylim=(-2,102),ylabel="Probability (%)",xlabel="New eligible events")
bx.legend(loc="center left",bbox_to_anchor=(1.005,.65),fontsize=8,title="Solid: frozen\nDashed: attenuated")
bx.grid(axis="y",alpha=.2)
panel(bx,"b")
fig.subplots_adjust(left=.13,right=.82,top=.95,bottom=.11,hspace=.48)
save(fig,"gwtc_two_futures")
fig_receipt["forecast"]={"grid":4096,"attenuation":atten,"probs":probs,"forecast_source_sha256":sha(R/"validation/GWTC7/POWER_FORECAST.md")}
fig_receipt["outreach_sources"]={p.name:sha(p) for p in sorted((OUT/"outreach").glob("*.webp"))}
(OUT/"scientific_figure_receipt.json").write_text(json.dumps(fig_receipt,indent=2)+"\n")
print(json.dumps({key:fig_receipt[key] for key in ["posterior","accumulation","forecast"]},indent=2))
