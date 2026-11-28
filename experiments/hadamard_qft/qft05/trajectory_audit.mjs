// HAD-QFT-05 S1: symmetry ladder and polar-phase trajectory audit.
// No external dependencies. Complex vectors are interleaved real/imag.
function assert(ok,msg="check failed"){if(!ok)throw Error(msg);}

function rng(seed){let s=seed>>>0;return()=>{s=(Math.imul(s,1664525)+1013904223)>>>0;return s/4294967296;};}

function label(x,p,n){if(x===0)return [0,0];let j=n;while(x%p===0){x/=p;j--;}return [j,x];}

function partitions(p,n){const N=p**n,ls=Array.from({length:N},(_,x)=>label(x,p,n));return Array.from({length:n+1},(_,s)=>{let keys=new Map(),groups=[],which=new Int32Array(N);for(let x=0;x<N;x++){const [j,u]=ls[x],k=`${j}:${j===0?0:u%p**Math.min(s,j)}`;if(!keys.has(k)){keys.set(k,groups.length);groups.push([]);}const a=keys.get(k);groups[a].push(x);which[x]=a;}const w=groups.map(g=>Math.sqrt(g.length));return {s,groups,which,w,d:groups.length};});}

function embed(P,y){const x=new Float64Array(2*P.which.length);for(let i=0;i<P.which.length;i++){const a=P.which[i];x[2*i]=y[2*a]/P.w[a];x[2*i+1]=y[2*a+1]/P.w[a];}return x;}

function project(P,x){const y=new Float64Array(2*P.d);for(let i=0;i<P.which.length;i++){const a=P.which[i];y[2*a]+=x[2*i]/P.w[a];y[2*a+1]+=x[2*i+1]/P.w[a];}return y;}

function norm(x){let a=0;for(const y of x)a+=y*y;return Math.sqrt(a);}

function diff(x,y){assert(x.length===y.length);return norm(Float64Array.from(x,(v,i)=>v-y[i]));}

function mv(A,d,x){const y=new Float64Array(2*d);for(let i=0;i<d;i++)for(let j=0;j<d;j++){const k=2*(i*d+j),a=A[k],b=A[k+1],c=x[2*j],e=x[2*j+1];y[2*i]+=a*c-b*e;y[2*i+1]+=a*e+b*c;}return y;}

function spectralKernels(p,n,t){const N=p**n,ls=Array.from({length:N},(_,x)=>label(x,p,n)[0]);const g=Array.from({length:n+1},(_,j)=>[Math.cos(t*j),-Math.sin(t*j)]);const a=g.map(([re,im],j)=>j<n?[re-g[j+1][0],im-g[j+1][1]]:[re,im]);const tree=new Float64Array(2*N),direct=new Float64Array(2*N);for(let k=0;k<N;k++){for(let j=0;j<=n;j++)if(k%p**j===0){tree[2*k]+=a[j][0]*p**j/N;tree[2*k+1]+=a[j][1]*p**j/N;}for(let x=0;x<N;x++){const th=2*Math.PI*x*k/N,c=Math.cos(th),s=Math.sin(th),[re,im]=g[ls[x]];direct[2*k]+=(re*c-im*s)/N;direct[2*k+1]+=(re*s+im*c)/N;}}assert(diff(tree,direct)<1e-10,"independent Fourier kernel disagreement");return {tree,direct,error:diff(tree,direct)};}

function reducedKernel(P,k){const N=P.which.length,A=new Float64Array(2*P.d*P.d);for(let i=0;i<N;i++)for(let j=0;j<N;j++){const a=P.which[i],b=P.which[j],l=2*(a*P.d+b),m=2*((i-j+N)%N),w=P.w[a]*P.w[b];A[l]+=k[m]/w;A[l+1]+=k[m+1]/w;}return A;}

function fullHop(k,x){const N=x.length/2,y=new Float64Array(2*N);for(let i=0;i<N;i++)for(let j=0;j<N;j++){const l=2*((i-j+N)%N),a=k[l],b=k[l+1],c=x[2*j],d=x[2*j+1];y[2*i]+=a*c-b*d;y[2*i+1]+=a*d+b*c;}return y;}

function phaseFull(x,v){const y=new Float64Array(x.length);for(let i=0;i<v.length;i++){const c=Math.cos(v[i]),s=Math.sin(v[i]);y[2*i]=c*x[2*i]-s*x[2*i+1];y[2*i+1]=s*x[2*i]+c*x[2*i+1];}return y;}

function phaseStats(P,v){return P.groups.map(g=>{let re=0,im=0;for(const i of g){re+=Math.cos(v[i])/g.length;im+=Math.sin(v[i])/g.length;}const r=Math.hypot(re,im),c=r>1e-15?re/r:1,s=r>1e-15?im/r:0;let polar2=0,projection2=0;for(const i of g){polar2+=((Math.cos(v[i])-c)**2+(Math.sin(v[i])-s)**2)/g.length;projection2+=((Math.cos(v[i])-re)**2+(Math.sin(v[i])-im)**2)/g.length;}assert(Math.abs(polar2-2*(1-r))<1e-12&&Math.abs(projection2-(1-r*r))<1e-12,"phase identities");return {re,im,c,s,polar2,projection2};});}

function approxPhase(y,stats,polar){let local=0,worst=0;const out=new Float64Array(y.length);for(let j=0;j<stats.length;j++){const z=stats[j],q=polar?z.polar2:z.projection2,a=polar?z.c:z.re,b=polar?z.s:z.im,re=y[2*j],im=y[2*j+1];local+=q*(re*re+im*im);worst=Math.max(worst,q);out[2*j]=a*re-b*im;out[2*j+1]=a*im+b*re;}return {out,local:Math.sqrt(local),worst:Math.sqrt(worst)};}

function phaseSchedule(p,n,step,scale){return Float64Array.from({length:p**n},(_,x)=>{const [j,u]=label(x,p,n);if(!j)return 0;const s=1+step%Math.min(n,3),m=p**Math.min(j,s),r=u%m;return .15*Math.sin((j+1)*(step+1)*.37)+scale*(.65*Math.sin(2*Math.PI*r/m+.2*step)+.35*Math.cos(.41*(j+1)*(r+1)));});}

function trajectory(p,n,seed,scale,cap,parts,hops,k,mode){const N=p**n,rand=rng(seed),T=12;let y=Float64Array.from({length:2*parts[0].d},()=>2*rand()-1);const m=norm(y);y=Float64Array.from(y,v=>v/m);let full=embed(parts[0],y),s=0,bound=0,worst=0,work=0,peak=parts[0].d,maxerr=0,maxLocal=0,history=[];if(mode==="partial"){s=Math.min(n,p===2?2:1);y=project(parts[s],full);}for(let step=0;step<T;step++){full=phaseFull(fullHop(k,full),phaseSchedule(p,n,step,scale));const v=phaseSchedule(p,n,step,scale),polar=mode!=="radial_projected";const start=embed(parts[s],y);let chosen=null;for(let next=s;next<parts.length;next++){const P=parts[next],pre=mv(hops[next],P.d,project(P,start)),z=approxPhase(pre,phaseStats(P,v),polar);if(mode!=="adaptive"||bound+z.local<=cap+1e-12||next===parts.length-1){chosen={next,P,pre,z};break;}}const {next,P,pre,z}=chosen;const projected=embed(P,z.out),exact=phaseFull(embed(P,pre),v);const localError=diff(projected,exact);maxLocal=Math.max(maxLocal,Math.abs(localError-z.local));assert(Math.abs(localError-z.local)<1e-10,"state-weighted phase certificate");s=next;y=z.out;bound+=z.local;worst+=z.worst;work+=P.d;peak=Math.max(peak,P.d);const error=diff(full,projected);maxerr=Math.max(maxerr,error);assert(error<=bound+1e-9,"trajectory bound");assert(!polar||Math.abs(norm(y)-1)<1e-10,"polar norm");if(mode==="adaptive")assert(bound<=cap+1e-9,"budget");history.push({step,s,dimension:P.d,error,bound,local:z.local});}return {p,n,N,seed,scale,cap,mode,final_error:history.at(-1).error,max_error:maxerr,certificate:bound,worst_certificate:worst,peak_dimension:peak,mean_dimension:work/T,dimension_fraction:work/(T*N),max_local_identity_error:maxLocal,history};}

function runTrajectories(){const rows=[],settings=[],scales=[0,.01,.05,.2,.7],caps=[.05,.2];for(const [p,n] of [[2,7],[3,4],[5,3],[7,2]]){const P=partitions(p,n),K=spectralKernels(p,n,.417),hops=P.map(Q=>reducedKernel(Q,K.tree));let inter=0;for(let s=0;s<P.length;s++){const Q=P[s];for(let j=0;j<Q.d;j++){const e=new Float64Array(2*Q.d);e[2*j]=1;inter=Math.max(inter,diff(embed(Q,mv(hops[s],Q.d,e)),fullHop(K.direct,embed(Q,e))));}}assert(inter<1e-10,"hopping invariance");settings.push({p,n,N:p**n,dimensions:P.map(Q=>Q.d),kernel_error:K.error,intertwining_error:inter});for(const seed of [11,29,57])for(const scale of scales){for(const mode of ["radial_projected","radial_polar","partial"])rows.push(trajectory(p,n,seed,scale,0,P,hops,K.direct,mode));for(const cap of caps)rows.push(trajectory(p,n,seed,scale,cap,P,hops,K.direct,"adaptive"));}}const avg=(a,k)=>a.reduce((s,r)=>s+r[k],0)/a.length;const groups=[];for(const scale of scales)for(const [mode,cap] of [["radial_projected",0],["radial_polar",0],["partial",0],["adaptive",.05],["adaptive",.2]]){const a=rows.filter(r=>r.scale===scale&&r.mode===mode&&r.cap===cap);groups.push({scale,mode,cap,n:a.length,mean_final_error:avg(a,"final_error"),max_final_error:Math.max(...a.map(r=>r.final_error)),mean_certificate:avg(a,"certificate"),mean_dimension_fraction:avg(a,"dimension_fraction"),max_peak_dimension_fraction:Math.max(...a.map(r=>r.peak_dimension/r.N))});}return {scope:"CPU_SYNTHETIC_PHASE_TRAJECTORIES",settings,rows:rows.length,steps:12*rows.length,max_local_identity_error:Math.max(...rows.map(r=>r.max_local_identity_error)),groups,trajectories:rows};}

export {partitions,phaseStats,runTrajectories};
