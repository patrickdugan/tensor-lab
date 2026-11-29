// HAD-QFT-18: complete admission path and independent depth-sweep radial comparator.
import {ctx,atom,add,fft,phaseMask,prune,dense,distance,gramNorm} from '../qft07/weyl_cells.mjs';
import {lazyRadial} from '../qft07/lazy_radial.mjs';
import {roots15,schedule15,baselineStep15} from '../qft15/ledger.mjs';
import {stableSplit} from '../qft15/candidate.mjs';
import {initRuns,step17} from '../qft17/runs.mjs';
import {compiledRuns,extraRoots} from '../qft17/compiled.mjs';
import {fixedExecute17} from '../qft17/execute.mjs';
function ok(v,m="assertion"){if(!v)throw Error(m);}

function valuation(C,a){if(a===0n)return C.n;let v=0;const p=BigInt(C.p);while(a%p===0n){a/=p;v++;}return v;}

function mul(a,b,c,d){return [a*c-b*d,a*d+b*c];}

function scale(A,c,d){const [re,im]=mul(A.re,A.im,c,d);return {...A,re,im};}

function random(seed){let s=seed>>>0;return()=>{s=(Math.imul(s,1664525)+1013904223)>>>0;return s/4294967296;};}

function amp(A){return Math.hypot(A.re,A.im);}

function zeroMass(C,M){let s=0;for(const A of M.values())if(A.a===0n&&A.l<C.n)s+=amp(A);return s;}

function cutoff(C,m,eps){let R=0;while(R<C.n&&2*m*C.w[R+1]>eps)R++;return R;}

function coeffDist(A,B){let s=0;for(const [k,a] of A){const b=B.get(k);s+=Math.hypot(a.re-(b?.re??0),a.im-(b?.im??0));}for(const [k,b] of B)if(!A.has(k))s+=amp(b);return s;}

function sweepRadial(C,M,theta,cap){
 const x=C.w[1],mass=zeroMass(C,M),R=cutoff(C,mass,cap),g=Array.from({length:C.n+1},(_,j)=>[Math.cos(theta*j),-Math.sin(theta*j)]),out=new Map(),events=new Map();let generated=0,emitted=0,bound=0,first=C.n+1,last=0,visits=0;
 function event(k,A,sign,w){if(k>C.n)return;if(!events.has(k))events.set(k,[]);events.get(k).push({b:A.b,re:sign*w*A.re,im:sign*w*A.im,count:sign});first=Math.min(first,k);last=Math.max(last,k);}
 for(const A of M.values()){
  add(out,scale(A,...g[A.a===0n?C.n-A.l:C.n-valuation(C,A.a)]));generated++;emitted++;
  if(A.a!==0n)continue;const q=Math.min(R,C.n-A.l);generated+=q;if(q<C.n-A.l)bound+=2*amp(A)*C.w[R+1];
  if(q){event(A.l+1,A,1,x);event(A.l+q+1,A,-1,C.w[q+1]);last=Math.max(last,A.l+q);}
 }
 let active=new Map();
 function put(next,b,re,im,count){let z=next.get(b);if(!z){z={re:0,im:0,count:0};next.set(b,z);}z.re+=re;z.im+=im;z.count+=count;}
 for(let k=first;k<=last;k++){
  const mod=C.P[C.n-k],next=new Map();for(const [b,z] of active){put(next,b%mod,z.re*x,z.im*x,z.count);visits++;}
  for(const e of events.get(k)??[]){put(next,e.b%mod,e.re,e.im,e.count);visits++;}
  active=new Map();const u=g[C.n-k],v=g[C.n-k+1];
  for(const [b,z] of next){ok(z.count>=0,"active count");if(!z.count)continue;active.set(b,z);const [re,im]=mul(z.re,z.im,u[0]-v[0],u[1]-v[1]);add(out,atom(C,k,0n,b,re,im));emitted++;visits++;}
 }
 ok(bound<=cap+1e-12,"sweep tail budget");return {out,generated,emitted,bound,cutoff:R,visits};
}

function sweepStep18(C,M,c,s){const R=sweepRadial(C,M,s.hop,c.tailBudget/c.T);let V=R.out;for(const mask of s.freq)V=phaseMask(C,V,...mask);for(const mask of s.pos)V=fft(C,phaseMask(C,fft(C,V,-1),...mask),1);const q=prune(V,c.K,c.pruningBudget/c.T);return {M:q.out,generated:R.generated,emitted:R.emitted,cutoff:R.cutoff,tail:R.bound,prune:q.bound,pruned:q.removed,peak:Math.max(R.out.size,V.size,q.out.size),visits:R.visits};}

function cases18(){return [
 {id:"admitted255",p:2,n:255,seed:170201,T:64,rootCount:4,strength:.005,interval:8,K:32,group:"development"},
 {id:"admitted511",p:2,n:511,seed:170203,T:64,rootCount:4,strength:.002,interval:8,K:32,group:"development"},
 {id:"fresh255",p:2,n:255,seed:180211,T:64,rootCount:4,strength:.005,interval:8,K:32,group:"transfer"},
 {id:"fresh511",p:2,n:511,seed:180223,T:64,rootCount:4,strength:.004,interval:8,K:32,group:"transfer"},
 {id:"ternary",p:3,n:127,seed:170207,T:32,rootCount:4,strength:.004,interval:8,K:32,group:"reject_control"},
 {id:"strong",p:2,n:127,seed:71029,T:16,K:32,kind:"prior",family:"localized",group:"reject_control"}
 ].map(c=>({kind:"phase",hard:512,stopRadius:2,tailBudget:.03,pruningBudget:.03,switchCap:.01,errorCap:.03,...c}));}

function input18(C,c){return c.kind==="prior"?roots15(C,c):extraRoots(C,c);}

function baseline18(C,M,c,mode){let generated=0,emitted=0,visits=0,peak=M.size,tail=0,pruning=0;for(let t=0;t<c.T;t++){const s=schedule15(C,c,t),z=mode==="sweep"?sweepStep18(C,M,c,s):baselineStep15(C,M,c,s);M=z.M;generated+=z.generated;emitted+=z.emitted??z.generated;visits+=z.visits??0;peak=Math.max(peak,z.peak);tail+=z.tail;pruning+=z.prune;ok(M.size<=c.hard,"baseline cap");}ok(tail<=c.tailBudget+1e-9&&pruning<=c.pruningBudget+1e-9,"baseline budget");return {M,mode,admitted:false,generated,emitted,visits,peak,tail,pruning,errorBound:tail+pruning};}

function hybrid18(C,M,c){const L=initRuns(C,M);let protectedGenerated=0,covered=0,maskCount=0;
 for(let t=0;t<c.T;t++){const s=schedule15(C,c,t);maskCount+=s.freq.length+s.pos.length;if(L.active){const q=step17(C,L,c,s,"one",compiledRuns);protectedGenerated+=q.o.collective;covered++;}}
 const split=stableSplit(C,M,c.switchCap),candidateWork=split.projections+split.terms.length*(c.T+maskCount),net=protectedGenerated-L.work-candidateWork;
 const meta={protectedGenerated,ledgerWork:L.work,covered,candidateWork,net,peakRuns:L.peakRuns};let candidate=null;
 if(net>0){candidate=fixedExecute17(C,M,c,split);ok(candidate.work===candidateWork,"one-pass candidate work");if(candidate.err<=c.errorCap){return {M:candidate.M,mode:"hybrid",admitted:true,...meta,generated:candidate.generated,emitted:candidate.generated,peak:Math.max(M.size,candidate.terms),tail:0,pruning:0,errorBound:candidate.err,candidateAttempted:true};}}
 const b=baseline18(C,M,c,"legacy");return {...b,mode:"hybrid",...meta,candidateAttempted:!!candidate};
}

function solve18(c,mode){const C=ctx(c.p,c.n),M=input18(C,c);if(mode==="hybrid")return hybrid18(C,M,c);return baseline18(C,M,c,mode);}

function gramDiff18(C,A,B){const D=new Map();for(const A0 of A.values())add(D,A0);for(const B0 of B.values())add(D,scale(B0,-1,0));return gramNorm(C,D);}

function scalarReceipt18(z){const {M,...r}=z;return {...r,finalAtoms:M.size};}

function audit18(){let primitiveChecks=0,maxCoeff=0,maxDense=0;for(const [p,n] of [[2,6],[3,4],[5,3],[2,31],[2,127],[2,511]]){const C=ctx(p,n),r=random(180031+p+n);for(let t=0;t<24;t++){const M=new Map();for(let i=0;i<1+t%16;i++){const l=Math.floor(r()*(n+1)),a=i%4===0?BigInt(Math.floor(r()*p**Math.min(l,3))):0n,b=BigInt(Math.floor(r()*p**Math.min(n-l,5)));add(M,atom(C,l,a,b,.5*(r()-.5),.5*(r()-.5)));}const angle=.8*(r()-.5),cap=[0,.0001,.03,.5][t%4],A=lazyRadial(C,M,angle,cap),B=sweepRadial(C,M,angle,cap),e=coeffDist(A.out,B.out);ok(A.cutoff===B.cutoff&&A.generated===B.generated&&Math.abs(A.bound-B.bound)<1e-12&&e<1e-9,"sweep primitive "+JSON.stringify({p,n,t,e}));maxCoeff=Math.max(maxCoeff,e);if(C.N<=128n){const d=distance(dense(C,A.out),dense(C,B.out));maxDense=Math.max(maxDense,d);ok(d<1e-9,"sweep dense");}primitiveChecks++;}}
 const rows=[];for(const c of cases18()){const C=ctx(c.p,c.n),A=solve18(c,"legacy"),B=solve18(c,"sweep"),H=solve18(c,"hybrid"),d=gramDiff18(C,A.M,B.M),h=gramDiff18(C,A.M,H.M);ok(d<=A.errorBound+B.errorBound+1e-7&&h<=A.errorBound+H.errorBound+1e-7,"endpoint certificate");if(H.admitted)ok(H.net>0&&H.errorBound<=c.errorCap&&H.protectedGenerated<=A.generated,"admission gate");else ok(h<1e-7,"fallback endpoint");rows.push({id:c.id,group:c.group,p:c.p,n:c.n,T:c.T,legacy:scalarReceipt18(A),sweep:scalarReceipt18(B),hybrid:scalarReceipt18(H),sweepDistance:d,hybridDistance:h});}
 ok(rows.filter(r=>r.id.startsWith("admitted")).every(r=>r.hybrid.admitted),"frozen admissions");return {scope:"SWEEP_PRIMITIVES_AND_END_TO_END_ADMISSION",primitiveChecks,maxCoeff,maxDense,rows};}

export {sweepRadial,cases18,solve18,scalarReceipt18,audit18};
