
const PI=Math.PI, TAU=2*PI,N=173,NT=344,J=20,THRESHOLD=27.74937425490783;
function rng(seed){let s=seed>>>0;return ()=>{s=(s+0x6D2B79F5)>>>0;let t=s;t=Math.imul(t^(t>>>15),t|1);t^=t+Math.imul(t^(t>>>7),t|61);return ((t^(t>>>14))>>>0)+0.5;};}
function random(seed){const r=rng(seed);return ()=>r()/4294967296;}
function gauss(u){return Math.sqrt(-2*Math.log(u()))*Math.cos(TAU*u());}
function gh(n=40){let x=[],w=[],z=0;for(let i=0;i<Math.ceil(n/2);i++){if(i===0)z=Math.sqrt(2*n+1)-1.85575*(2*n+1)**(-1/6);else if(i===1)z-=1.14*n**.426/z;else if(i===2)z=1.86*z-.86*x[0];else if(i===3)z=1.91*z-.91*x[1];else z=2*z-x[i-2];let dp;
 for(let t=0;t<30;t++){let p=PI**(-.25),q=0;for(let j=1;j<=n;j++){let r=q;q=p;p=z*Math.sqrt(2/j)*q-Math.sqrt((j-1)/j)*r;}dp=Math.sqrt(2*n)*q;let dz=p/dp;z-=dz;if(Math.abs(dz)<2e-15)break;}
 x.push(z);w.push(2/(dp*dp)/Math.sqrt(PI));}
 return {x:x.concat(x.map(v=>-v)),w:w.concat(w)};
}
const GH=gh();
function damping(k,h,n=J+2,exact=false){let d=new Float64Array(n+1);for(let j=0;j<=n;j++)d[j]=exact?Math.exp(-.5*(j*k*h)**2):GH.x.reduce((s,x,i)=>s+GH.w[i]*Math.cos(Math.SQRT2*j*k*h*x),0);return d;}
function moments(x,k,d,n=x.length){let r=new Float64Array(d.length),s=new Float64Array(d.length);for(let i=0;i<n;i++){let c=Math.cos(k*x[i]),v=Math.sin(k*x[i]),a=1,b=0;for(let j=0;j<r.length;j++){r[j]+=a;s[j]+=b;let a1=a*c-b*v;b=a*v+b*c;a=a1;}}for(let j=0;j<r.length;j++){r[j]*=d[j]/n;s[j]*=d[j]/n;}return {r,s};}
function bess(A,jmax=J){let out=new Float64Array(jmax+1),v=1;for(let j=0;j<=jmax;j++){if(j)v*=A/(2*j);let t=v,s=v;for(let m=1;m<=40;m++){t*=A*A/(4*m*(m+j));s+=t;if(Math.abs(t)<1e-17*Math.max(1,Math.abs(s)))break;}out[j]=s;}return out;}
// Fourier expansion of the exact 40-node GH objective. j=1,2 give its gradient and Hessian.
function mgf(a,b,M){let A=Math.hypot(a,b),cs=A?a/A:1,sn=A?-b/A:0,ir=1,ii=0,I=bess(A);let qr=new Float64Array(3),qi=new Float64Array(3);for(let l=0;l<=J;l++){for(let sign of l?[1,-1]:[1]){let pr=I[l]*ir,pi=I[l]*ii*sign;for(let j=0;j<3;j++){let idx=j+l*sign,r=M.r[Math.abs(idx)],s=M.s[Math.abs(idx)]*(idx<0?-1:1);qr[j]+=pr*r-pi*s;qi[j]+=pr*s+pi*r;}}let t=ir*cs-ii*sn;ii=ir*sn+ii*cs;ir=t;}let Z=qr[0],u=qr[1]/Z,v=qi[1]/Z;return {logz:Math.log(Z),u,v,H11:(1+qr[2]/Z)/2-u*u,H22:(1-qr[2]/Z)/2-v*v,H12:qi[2]/(2*Z)-u*v};}
function directGH(train,k,h,a,b){let z=0;for(let x of train)for(let i=0;i<GH.x.length;i++){let t=k*(x+Math.SQRT2*h*GH.x[i]);z+=GH.w[i]*Math.exp(a*Math.cos(t)+b*Math.sin(t));}return Math.log(z/train.length);}
function sums(x,k,n=x.length){let c=0,s=0;for(let i=0;i<n;i++){c+=Math.cos(k*x[i]);s+=Math.sin(k*x[i]);}return [c,s];}
function fit(x,k,h,ds=damping(k,h)){let [c,s]=sums(x,k,N);let m=moments(x,k,ds,N),u=c/N,v=s/N;let a=0,b=0,cur=mgf(a,b,m),val=0,iter=0;const clip=z=>Math.max(-3,Math.min(3,z));for(;iter<45;iter++){let g=u-cur.u,f=v-cur.v;let ac=(a>=3-1e-10&&g>0)||(a<=-3+1e-10&&g<0),bc=(b>=3-1e-10&&f>0)||(b<=-3+1e-10&&f<0);if(ac)g=0;if(bc)f=0;if(Math.max(Math.abs(g),Math.abs(f))<3e-10)break;let d=cur.H11*cur.H22-cur.H12**2,da=ac?0:bc?g/cur.H11:(cur.H22*g-cur.H12*f)/d,db=bc?0:ac?f/cur.H22:(cur.H11*f-cur.H12*g)/d;
 let accepted=false;for(let t=1;t>1e-10;t/=2){let aa=clip(a+t*da),bb=clip(b+t*db);if((aa-a)*g+(bb-b)*f<=0){aa=clip(a+t*g);bb=clip(b+t*f);}let next=mgf(aa,bb,m),nn=aa*u+bb*v-next.logz;if(nn>=val-1e-14){a=aa;b=bb;cur=next;val=nn;accepted=true;break;}}if(!accepted)break;}
 let pg=Math.max(Math.abs(clip(a+u-cur.u)-a),Math.abs(clip(b+v-cur.v)-b));if(pg>2e-7)throw Error("fit nonconvergence "+[k,h,pg,a,b]);let [C,S]=sums(x,k);return {a,b,logz:cur.logz,train:2*N*val,T:2*(a*C+b*S-x.length*cur.logz),pg};}
function bandwidth(x){let m=0,v=0;for(let i=0;i<N;i++)m+=x[i]/N;for(let i=0;i<N;i++)v+=(x[i]-m)**2/(N-1);let base=Math.sqrt(v)*N**(-.2),candidates=[.5,.75,1,1.25,1.5,2,2.5],best=-Infinity,winner=0;
 let vals=candidates.map(()=>new Float64Array(N)),g=candidates.map(c=>-.5/(base*c)**2);
 for(let i=0;i<N;i++)for(let j=0;j<i;j++){let d=(x[i]-x[j])**2;for(let l=0;l<7;l++){let w=Math.exp(d*g[l]);vals[l][i]+=w;vals[l][j]+=w;}}
 for(let l=0;l<7;l++){let h=base*candidates[l],ll=0;for(let i=0;i<N;i++)ll+=Math.log(Math.max(1e-300,vals[l][i]/((N-1)*Math.sqrt(TAU)*h)));if(ll>best){winner=h;best=ll;}}return winner;}
function score(x,k,a,b,z){let [c,s]=sums(x,k);return 2*(a*c+b*s-x.length*z);}
function kdeSampler(data,u){return ()=>data.train[Math.floor(u()*N)]+data.h*gauss(u);}
function proposalMoment(data,k){return moments(data.train,k,damping(k,data.h,J+2,true));}
function proposal(data,u,k=9.7,M=proposalMoment(data,k)){const p=[],angles=24;for(let [r,t] of [[0,0],[.22,.22],[.34,.34],[.46,.46],[.60,.60],[.22,.46],[.46,.22],[.15,.35],[.35,.15]])for(let j=0;j<angles;j++){let a=r*Math.cos(TAU*j/angles),b=r*Math.sin(TAU*j/angles),c=t*Math.cos(TAU*j/angles),d=t*Math.sin(TAU*j/angles);p.push({a,b,A:r,c,d,B:t,lz:N*mgf(a,b,M).logz+(NT-N)*mgf(c,d,M).logz});}return p;}
function sample(sampler,u,k,p){let x=new Float64Array(NT),component=p? p[Math.floor(u()*p.length)]:null;let c=0,s=0,C=0,S=0;for(let i=0;i<NT;i++){for(;;){let t=sampler(),ct=Math.cos(k*t),st=Math.sin(k*t);if(component&&Math.log(u())>(i<N?component.a*ct+component.b*st-component.A:component.c*ct+component.d*st-component.B))continue;x[i]=t;if(i<N){c+=ct;s+=st;}else{C+=ct;S+=st;}break;}}let w=1;if(component){let v=p.map(q=>q.a*c+q.b*s+q.c*C+q.d*S-q.lz),max=Math.max(...v);w=Math.exp(-max)*p.length/v.reduce((sum,t)=>sum+Math.exp(t-max),0);}return {x,w};}
function checkGH(){let a=GH.w.reduce((s,x)=>s+x,0),b=GH.w.reduce((s,x,i)=>s+x*GH.x[i]**2,0);if(Math.abs(a-1)>1e-12||Math.abs(b-.5)>1e-12)throw Error("GH nodes invalid "+[a,b]);return [a,b];}

function structuredModel(params,k,u){const G=4096,lo=Math.log(params.z_min),d=(Math.log(params.z_max)-lo)/(G-1),grid=Array.from({length:G},(_,i)=>Math.exp(lo+i*d)),p=grid.map(z=>(z/params.break_z)**(z<=params.break_z?params.alpha_low:params.alpha_high)),g=grid.map(z=>Math.exp(-.5*Math.min(1400,((z-params.peak_mu)/params.peak_sigma)**2)));
 function trap(v){let sum=0;for(let i=0;i<G-1;i++)sum+=(v[i]+v[i+1])*.5*(grid[i+1]-grid[i]);return sum;}
 const pn=trap(p),gn=trap(g),f=grid.map((z,i)=>((1-params.peak_fraction)*p[i]/pn+params.peak_fraction*g[i]/gn)*(z/params.z_max)**params.selection_gamma),fn=trap(f);let cdf=[0],weights=[];for(let i=0;i<G-1;i++){let v=(f[i]+f[i+1])*.5*(grid[i+1]-grid[i])/fn;weights.push(v);cdf.push(cdf[i]+v);}const total=cdf[G-1];cdf=cdf.map(v=>v/total);
 const M={r:new Float64Array(J+3),s:new Float64Array(J+3)};for(let j=0;j<=J+2;j++){let t=j*k,aa=0,bb=0;for(let i=0;i<G-1;i++){let c=t*Math.log(grid[i]);aa+=weights[i]*Math.cos(c)/total;bb+=weights[i]*Math.sin(c)/total;}let er=Math.exp(d)*Math.cos(t*d)-1,ei=Math.exp(d)*Math.sin(t*d),dr=Math.expm1(d),den=(1+t*t)*dr,fr=(er+t*ei)/den,fi=(ei-t*er)/den;M.r[j]=aa*fr-bb*fi;M.s[j]=aa*fi+bb*fr;}
 return {M,sampler:()=>{let r=u(),l=0,h=G-1;while(h-l>1){let m=(h+l)>>1;if(cdf[m]<=r)l=m;else h=m;}return Math.log(grid[l]+(grid[h]-grid[l])*(r-cdf[l])/(cdf[h]-cdf[l]));}};}

function runBlock(data,seed,n,importance=true,doB=true,struct=null){
 const u=random(seed),k=9.7,f=data.f,model=struct?structuredModel(struct,k,u):null,sampler=model?model.sampler:kdeSampler(data,u),p=importance?proposal(data,u,k,model?model.M:undefined):null,ds=damping(k,data.h),thresholds=[5,10,15,20,THRESHOLD],labels=doB?["fixed","A","B"]:["fixed","A"],out={seed,n,importance,results:{},weights:[0,0],h:{},directMax:0,fitMax:0};
 for(let l of labels)out.results[l]=thresholds.map(t=>({t,hits:0,sum:0,sq:0,max:0}));
 for(let i=0;i<n;i++){let {x,w}=sample(sampler,u,k,p);out.weights[0]+=w;out.weights[1]+=w*w;let a=fit(x,k,data.h,ds),values={fixed:score(x,k,f.a_cos,f.b_sin,Math.log(f.normalizer_Z)),A:a.T};out.fitMax=Math.max(out.fitMax,a.pg);
 if(i<3)out.directMax=Math.max(out.directMax,Math.abs(directGH(Array.from(x.slice(0,N)),k,data.h,a.a,a.b)-a.logz));
 if(doB){let h=bandwidth(x),b=fit(x,k,h);values.B=b.T;out.h[h.toFixed(2)]=(out.h[h.toFixed(2)]||0)+1;out.fitMax=Math.max(out.fitMax,b.pg);if(i<3)out.directMax=Math.max(out.directMax,Math.abs(directGH(Array.from(x.slice(0,N)),k,h,b.a,b.b)-b.logz));}
 for(let l of labels)for(let r of out.results[l])if(values[l]>=r.t){r.hits++;r.sum+=w;r.sq+=w*w;r.max=Math.max(r.max,w);}
 }return out;
}

const GRID=Array.from({length:120},(_,i)=>.5+(40-.5)*i/119);
function fastDamping(k,h){let d=new Float64Array(J+3);for(let i=0;i<GH.x.length;i++){let t=Math.SQRT2*k*h*GH.x[i],c=Math.cos(t),s=Math.sin(t),a=1,b=0,w=GH.w[i];for(let j=0;j<d.length;j++){d[j]+=w*a;let aa=a*c-b*s;b=a*s+b*c;a=aa;}}return d;}
function scan(x){let h=bandwidth(x),best=null,max=-Infinity;for(let k of GRID){let r=fit(x,k,h,fastDamping(k,h));r.k=k;if(!best||r.train>best.train)best=r;max=Math.max(max,r.T);}return {best,max,h};}
function scanProposal(data){let components=[{k:9.7,a:0,b:0,A:0,lz:0,w:.2}];let grid=GRID.filter((_,i)=>i%3===0&&i>12);let count=grid.length*16*2;
 for(let k of grid){let M=proposalMoment(data,k);for(let A of [.36,.52])for(let j=0;j<16;j++){let phi=TAU*j/16,a=A*Math.cos(phi),b=A*Math.sin(phi);components.push({k,a,b,A,lz:NT*mgf(a,b,M).logz,w:.8/count});}}return components;}
function scanDraw(data,u,p){let r=u(),q=p[0];for(let item of p){r-=item.w;if(r<=0){q=item;break;}}let sampler=kdeSampler(data,u),x=new Float64Array(NT);for(let i=0;i<NT;i++)for(;;){let t=sampler();if(Math.log(u())<=q.a*Math.cos(q.k*t)+q.b*Math.sin(q.k*t)-q.A){x[i]=t;break;}}let cache=new Map(),logweights=p.map(v=>{if(!cache.has(v.k))cache.set(v.k,sums(x,v.k));let [c,s]=cache.get(v.k);return Math.log(v.w)+v.a*c+v.b*s-v.lz;});let max=Math.max(...logweights),w=Math.exp(-max)/logweights.reduce((a,b)=>a+Math.exp(b-max),0);return {x,w};}
function runScan(data,seed,n,Tobs,importance=true){let u=random(seed),p=importance?scanProposal(data):null,out={seed,n,weights:[0,0],selected:{t:Tobs,hits:0,sum:0,sq:0,max:0},envelope:{t:28.39455734241023,hits:0,sum:0,sq:0,max:0}};for(let i=0;i<n;i++){let {x,w}=p?scanDraw(data,u,p):sample(kdeSampler(data,u),u,9.7,null),r=scan(x);out.weights[0]+=w;out.weights[1]+=w*w;for(let [key,value] of [["selected",r.best.T],["envelope",r.max]]){let t=out[key];if(value>=t.t){t.hits++;t.sum+=w;t.sq+=w*w;t.max=Math.max(t.max,w);}}}return out;}

function requireOkay(ok,msg){if(!ok)throw Error(msg);}
function readCSV(text){let lines=text.trimEnd().split(/\r?\n/),h=lines.shift().split(",");return lines.map(l=>{let p=l.split(",");requireOkay(p.length===h.length,"CSV column mismatch");return Object.fromEntries(h.map((v,i)=>[v,p[i]]));});}
const MANIFEST_PIN="aced671f0e678243fd89f596cc5acdb83179ba801282182d8a9c7c44f5bf3b48";
function readData(read,digest){
 const manifestPath="validation/GWTC7/FROZEN_MANIFEST.json",V="validation/GWTC6_20261217/",F=V+"frozen_inputs/tables/";
 requireOkay(digest(manifestPath)===MANIFEST_PIN,"manifest digest");const manifest=JSON.parse(read(manifestPath));requireOkay(Object.keys(manifest.sha256).length===21,"frozen inventory");
 for(let [p,h] of Object.entries(manifest.sha256))requireOkay(digest(p)===h,"frozen input "+p);
 const v3=JSON.parse(read(F+"gwtc_v3_frozen_unbinned_kde_mode.json")),v4=JSON.parse(read(F+"gwtc_v4_frozen_structured_null.json")),f=v4.fixed_mode,h=v3.selected_bandwidth;
 const split=readCSV(read(F+"gwtc_holdout_manifest.csv")),rows=readCSV(read(F+"gwtc_events_clean.csv")).filter(v=>v.is_primary_entry==="True"),cum=readCSV(read(V+"data/gwtc6_cumulative_clean.csv")).filter(v=>v.is_primary_entry==="True");
 const primary=new Map(rows.map(v=>[v.commonName,v])),cumulative=new Map(cum.map(v=>[v.commonName,v]));
 requireOkay(primary.size===rows.length&&cumulative.size===cum.length,"primary deduplication");const usable=v=>v&&Number.isFinite(Number(v.M_chirp))&&Number(v.M_chirp)>0;
 const train=split.filter(r=>r.split==="train").map(r=>primary.get(r.event_name)).filter(usable);
 const hold=new Set(split.filter(r=>r.split==="holdout").map(r=>r.event_name)),five=rows.filter(r=>hold.has(r.commonName)&&usable(r)),sixSource=JSON.parse(read(V+"results/gwtc6_included_events.json")),six=sixSource.names.map(n=>cumulative.get(n));
 requireOkay(train.length===173&&five.length===104&&six.length===67&&six.every(usable),"catalog counts");
 requireOkay(new Set([...train,...five,...six].map(r=>r.commonName)).size===344,"catalog overlap");
 const log=r=>Math.log(Number(r.M_chirp));for(let r of five)requireOkay(Number(r.M_chirp)===Number(cumulative.get(r.commonName)?.M_chirp),"GWTC-5 mass drift");
 for(let [i,r] of six.entries())requireOkay(Number(r.M_chirp)===sixSource.M_chirp[i],"GWTC-6 mass drift");
 const centers=v3.train_ell,sort=a=>[...a].sort((x,y)=>x-y),ts=sort(train.map(log)),cs=sort(centers);
 requireOkay(ts.length===cs.length&&ts.every((v,i)=>Math.abs(v-cs[i])<1e-12),"KDE center drift");
 const groups={};for(let r of [...train,...five,...six]){let k=sixSource.names.includes(r.commonName)?"GWTC-6":r.catalog_version;(groups[k]??=[]).push(log(r));}
 const fiveLogs=five.map(log),sixLogs=six.map(log);
 return {train:centers,five:fiveLogs,six:sixLogs,all:[...centers,...fiveLogs,...sixLogs],groups,f,h,structured:v4.structured_null_scenarios};
}
function verifyNumerics(data){const d=data,f=d.f;checkGH();const val=score(d.all,f.k,f.a_cos,f.b_sin,Math.log(f.normalizer_Z));requireOkay(Math.abs(val-THRESHOLD)<1e-9,"pooled statistic");let b=bandwidth(d.all),a=fit(d.all,f.k,b);requireOkay(Math.abs(b-d.h)<1e-12,"LOO bandwidth");requireOkay(Math.abs(a.a-f.a_cos)<1e-6&&Math.abs(a.b-f.b_sin)<1e-6,"refit coefficients");requireOkay(Math.abs(directGH(d.train,f.k,b,a.a,a.b)-a.logz)<1e-12,"direct GH");
 const scanOut=scan(d.all);requireOkay(Math.abs(scanOut.best.k-9.794117647058824)<1e-12,"V3 scan frequency");requireOkay(Math.abs(scanOut.best.train-12.285802031091107)<1e-6,"V3 scan objective");
 // Independent direct quadrature evaluations of tilted normalizer on each of three synthetic draws.
 const u=random(1986);for(let j=0;j<3;j++){let x=sample(kdeSampler(d,u),u,f.k,null).x,fitOut=fit(x,f.k,d.h);requireOkay(Math.abs(directGH(Array.from(x.slice(0,N)),f.k,d.h,fitOut.a,fitOut.b)-fitOut.logz)<1e-12,"synthetic GH");}
 const ledger=Object.entries(d.groups).map(([catalog,x])=>({catalog,n:x.length,T:score(x,f.k,f.a_cos,f.b_sin,Math.log(f.normalizer_Z))}));
 requireOkay(ledger.reduce((n,r)=>n+r.n,0)===344&&Math.abs(ledger.reduce((v,r)=>v+r.T,0)-val)<1e-9,"catalog score sum");
 return {frozen_inputs:21,manifest:MANIFEST_PIN,n:344,T:val,fit:a,scan:scanOut,ledger};
}

module.exports={readData,verifyNumerics,runBlock,runScan,fit,directGH,bandwidth,score};
if(require.main===module){
 const fs=require("node:fs"),path=require("node:path"),crypto=require("node:crypto");
 const root=path.resolve(__dirname,"../.."),read=p=>fs.readFileSync(path.join(root,p),"utf8"),digest=p=>crypto.createHash("sha256").update(fs.readFileSync(path.join(root,p))).digest("hex");
 const data=readData(read,digest),args=process.argv.slice(2);let r;
 if(args[0]==="--check"||!args.length)r=verifyNumerics(data);
 else if(args[0]==="--smoke"){r={check:verifyNumerics(data),simulation:runBlock(data,21912101,4,true,true)};}
 else {let [mode,seedText,nText,gamma]=args,seed=Number(seedText),n=Number(nText);requireOkay(Number.isInteger(seed)&&seed>=0&&seed<2**32&&Number.isInteger(n)&&n>0,"invalid seed or count");
   if(mode==="--ab")r=runBlock(data,seed,n,true,true);
   else if(mode==="--crude-a")r=runBlock(data,seed,n,false,false);
   else if(mode==="--crude-b")r=runBlock(data,seed,n,false,true);
   else if(mode==="--scan"||mode==="--crude-scan")r=runScan(data,seed,n,28.365263311369503,mode==="--scan");
   else if(mode==="--structured"){let v=data.structured.find(s=>s.selection_gamma===Number(gamma));requireOkay(!!v,"invalid scenario");r=runBlock(data,seed,n,true,true,v.params);}
   else throw Error("unknown mode");
 }
 console.log(JSON.stringify(r,null,2));
}
