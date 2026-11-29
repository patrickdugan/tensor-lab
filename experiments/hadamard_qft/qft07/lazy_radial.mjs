// HAD-QFT-07: lazy nested projector expansion with support-based tail bound.
import {atom,add,ctx,fft,project,phaseMask,prune,initial,schedule,dense,denseStep,distance,gramNorm} from './weyl_cells.mjs';
function ok(v,m="assertion"){if(!v)throw Error(m);}

function scale(A,c,d){const [re,im]=mul(A.re,A.im,c,d);return {...A,re,im};}

function mul(a,b,c,d){return [a*c-b*d,a*d+b*c];}

function valuation(C,a){if(a===0n)return C.n;let v=0;const p=BigInt(C.p);while(a%p===0n){a/=p;v++;}return v;}

function lazyRadial(C,M,t,cap){ok(Number.isFinite(cap)&&cap>=0,"tail cap");let mass=0;for(const A of M.values())if(A.a===0n&&A.l<C.n)mass+=Math.hypot(A.re,A.im);let cutoff=0;while(cutoff<C.n&&2*mass*C.w[cutoff+1]>cap)cutoff++;const g=Array.from({length:C.n+1},(_,j)=>[Math.cos(t*j),-Math.sin(t*j)]),out=new Map();let generated=0,bound=0,omitted=0;for(const A of M.values()){if(A.a!==0n){const [c,d]=g[C.n-valuation(C,A.a)];add(out,scale(A,c,d));generated++;continue;}const [c,d]=g[C.n-A.l];add(out,scale(A,c,d));generated++;const R=Math.min(cutoff,C.n-A.l);for(let l=A.l+1;l<=A.l+R;l++){const k=C.n-l,B=project(C,A,l,0n);add(out,scale(B,g[k][0]-g[k+1][0],g[k][1]-g[k+1][1]));generated++;}if(R<C.n-A.l){bound+=2*Math.hypot(A.re,A.im)*C.w[R+1];omitted+=C.n-A.l-R;}}ok(bound<=cap+1e-12,"lazy radial cap");return {out,generated,bound,omitted,cutoff};}

function lazyEvolve(C,T,K,pruningCap,tailCap){let M=initial(C),pruning=0,tail=0,generated=0,omitted=0,peak=M.size,history=[];for(let t=0;t<T;t++){const s=schedule(C,t),R=lazyRadial(C,fft(C,M,1),s.hop,tailCap/T);let V=phaseMask(C,R.out,...s.freq);V=fft(C,V,-1);V=phaseMask(C,V,...s.pos);V=phaseMask(C,V,...s.point);peak=Math.max(peak,V.size);const q=prune(V,K,Math.max(0,pruningCap-pruning));M=q.out;pruning+=q.bound;tail+=R.bound;generated+=R.generated;omitted+=R.omitted;history.push({step:t,atoms:M.size,cutoff:R.cutoff,generated:R.generated,omitted:R.omitted,tail_bound:R.bound,pruning_bound:q.bound});}return {M,atoms:M.size,peak,generated,omitted,tail,pruning,certificate:tail+pruning,history};}

function dictDifference(C,M,N){const D=new Map();for(const A of M.values())add(D,A);for(const A of N.values())add(D,scale(A,-1,0));return gramNorm(C,D);}

function primitiveTail(){const rows=[];for(const [p,n] of [[2,7],[3,4],[5,3]]){const C=ctx(p,n);for(const b of [0n,1n,C.P[n]-1n]){const M=new Map();add(M,atom(C,0,0n,b,.6,.8));const x=dense(C,M);for(let k=0;k<x.length/2;k++){const t=-.713*(C.n-valuation(C,BigInt(k))),[re,im]=mul(x[2*k],x[2*k+1],Math.cos(t),Math.sin(t));x[2*k]=re;x[2*k+1]=im;}for(const cap of [.25,.5,1,2]){const a=lazyRadial(C,M,.713,cap),err=distance(x,dense(C,a.out));ok(err<=a.bound+1e-10&&a.bound<=cap+1e-12,"primitive omitted-tail violation");rows.push({p,n,b:String(b),cap,cutoff:a.cutoff,omitted:a.omitted,bound:a.bound,error:err});}}}ok(rows.some(x=>x.omitted>0),"tail branch not exercised");return rows;}

function lazyAudit(){const small=[],large=[];for(const [p,n] of [[2,5],[2,7],[3,3],[5,2]]){const C=ctx(p,n);let full=dense(C,initial(C));for(let t=0;t<6;t++)full=denseStep(C,full,t);for(const cap of [.01,.1,.5])for(const K of [8,32]){const a=lazyEvolve(C,6,K,.05,cap),err=distance(full,dense(C,a.M));ok(err<=a.certificate+1e-10,"lazy dense bound");const {M,...z}=a;small.push({p,n,K,tail_cap:cap,error:err,...z});}}for(const [p,n] of [[2,127],[2,511],[3,127],[5,127]]){const C=ctx(p,n),baseline=lazyEvolve(C,4,64,.025,0);for(const cap of [1e-6,1e-3,.01]){const a=lazyEvolve(C,4,64,.025,cap),err=dictDifference(C,a.M,baseline.M);ok(err<=a.certificate+baseline.certificate+1e-9,"lazy vs exact-expansion diagnostic");const {M,...z}=a;large.push({p,n,tail_cap:cap,baseline_generated:baseline.generated,baseline_peak:baseline.peak,baseline_certificate:baseline.certificate,relative_to_baseline_gram_error:err,generated_ratio:baseline.generated/a.generated,...z});}}return {scope:"LAZY_NESTED_PROJECTOR_TAIL_BOUNDS",primitive:primitiveTail(),small,large};}

export {lazyRadial,lazyEvolve,lazyAudit};
