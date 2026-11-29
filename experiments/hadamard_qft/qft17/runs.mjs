// HAD-QFT-17: full symbolic shadow via geometric amplitude runs and dual occupancy sums.
import {ctx,atom,add} from '../qft07/weyl_cells.mjs';
import {roots15,schedule15,baselineStep15,occupation} from '../qft15/ledger.mjs';
import {maskFraction,candidateForecast} from '../qft15/candidate.mjs';
import {symInit,symView,configs16} from '../qft16/symbolic.mjs';
function ok(v,m="assertion"){if(!v)throw Error(m);}

function key(A){return A.l+":"+A.a+":"+A.b;}

function valuation(C,a){if(a===0n)return C.n;let v=0;const p=BigInt(C.p);while(a%p===0n){a/=p;v++;}return v;}

function mul(a,b,c,d){return [a*c-b*d,a*d+b*c];}

function random(seed){let s=seed>>>0;return()=>{s=(Math.imul(s,1664525)+1013904223)>>>0;return s/4294967296;};}

function amp(A){return Math.hypot(A.re,A.im);}

function chord(t){return 2*Math.abs(Math.sin(t/2));}

function zeroMass(C,M){let s=0;for(const A of M.values())if(A.a===0n&&A.l<C.n)s+=amp(A);return s;}

function cutoff(C,m,eps){let R=0;while(R<C.n&&2*m*C.w[R+1]>eps)R++;return R;}

function coeffDist(A,B){let s=0;for(const [k,a] of A){const b=B.get(k);s+=Math.hypot(a.re-(b?.re??0),a.im-(b?.im??0));}for(const [k,b] of B)if(!A.has(k))s+=amp(b);return s;}

function generatedWeight(C,A,R){return 1+(A.a===0n?Math.min(R,C.n-A.l):0);}

function initRuns(C,M){const roots=[...M.values()].filter(A=>A.a===0n),other=[...M.values()].filter(A=>A.a!==0n).map(A=>({...A})),events=new Set([C.n+1]);let work=M.size;for(const A of roots){events.add(A.l);events.add(A.l+1);work++;}for(let i=0;i<roots.length;i++)for(let j=0;j<i;j++){const a=roots[i],b=roots[j];events.add(C.n-valuation(C,a.b-b.b));work++;}const fixed=[...events].filter(k=>k>=0&&k<=C.n+1).sort((a,b)=>a-b);work+=fixed.length*Math.ceil(Math.log2(Math.max(2,fixed.length)));return {roots,other,fixed,theta:0,offsets:new Map(),E:0,cache:null,work,active:true,peakRuns:0};}

function buildRuns(C,L){if(L.cache)return {runs:L.cache,work:0};const breaks=new Set(L.fixed);let work=L.fixed.length;for(const k of L.offsets.keys()){breaks.add(k);breaks.add(k+1);work++;}const boundaries=[...breaks].filter(k=>k>=0&&k<=C.n+1).sort((a,b)=>a-b),offsets=[...L.offsets.entries()].sort((a,b)=>a[0]-b[0]);work+=boundaries.length*Math.ceil(Math.log2(Math.max(2,boundaries.length)))+offsets.length*Math.ceil(Math.log2(Math.max(2,offsets.length)));let off=0,j=0,runs=L.other.map(A=>({a:A.a,b:A.b,lo:A.l,hi:A.l,amp:amp(A)}));work+=L.other.length;for(let i=0;i+1<boundaries.length;i++){const k=boundaries[i],hi=boundaries[i+1]-1;if(k>C.n)break;while(j<offsets.length&&offsets[j][0]<=k){off+=offsets[j++][1];work++;}const d=L.theta+(L.offsets.get(k)??0),u=2*Math.sin(d/2)**2,v=Math.sin(d),groups=new Map();for(const A of L.roots){work++;if(A.l>k)continue;const b=A.b%C.P[C.n-k],id=String(b);let z=groups.get(id);if(!z){z={re:0,im:0,b};groups.set(id,z);}const a=C.w[k-A.l];let re=A.re*a,im=A.im*a;if(A.l<k){[re,im]=mul(re,im,u,v);}z.re+=re;z.im+=im;}for(const z of groups.values()){const m=Math.hypot(z.re,z.im);if(m>0)runs.push({a:0n,b:z.b,lo:k,hi,amp:m});work++;}}L.cache=runs;L.peakRuns=Math.max(L.peakRuns,runs.length);return {runs,work};}

function geo(C,a,k,len,power=1){if(len<=0)return 0;const x=C.w[1]**power;return a*C.w[k]**power*(-Math.expm1(len*Math.log(x)))/(1-x);}

function runMass(C,r,lo=r.lo,hi=r.hi){return geo(C,r.amp,lo-r.lo,hi-lo+1);}

function zeroRunMass(C,runs){let m=0;for(const r of runs)if(r.a===0n)m+=runMass(C,r,r.lo,Math.min(r.hi,C.n-1));return m;}

function maskRunMass(C,r,mask,domain){if(r.a!==0n)return r.amp*Math.sqrt(maskFraction(C,{l:r.lo,a:r.a,b:r.b},mask,domain));const [h,a]=mask,x=C.w[1];let lo=r.lo,hi=r.hi;if(domain==="freq"){if(a!==0n)hi=Math.min(hi,valuation(C,a));if(lo>hi)return 0;const b=Math.min(hi,h-1);let z=lo<=b?r.amp*x**(h-r.lo)*(b-lo+1):0;const k=Math.max(lo,h);return z+runMass(C,r,k,hi);}if((a-r.b)%C.P[h]!==0n)lo=Math.max(lo,C.n-valuation(C,a-r.b));if(lo>hi)return 0;const k=C.n-h,b=Math.min(hi,k);let z=runMass(C,r,lo,b);const j=Math.max(lo,k+1);if(j<=hi){const ratio=x*x;z+=r.amp*x**(2*j-r.lo-k)*(-Math.expm1((hi-j+1)*Math.log(ratio)))/(1-ratio);}return z;}

function sumG(C,R,lo,hi){if(lo>hi)return 0;const k=Math.min(hi,C.n-R);let z=k>=lo?(k-lo+1)*(R+1):0;const a=Math.max(lo,k+1);if(a<=hi)z+=(hi-a+1)*(2*(C.n+1)-a-hi)/2;return z;}

function dualRun(C,r,R,lambda){if(r.a!==0n)return {value:Math.min(1,lambda*r.amp),work:1};let value=0,work=0;const lo=r.lo,hi=r.hi,g=k=>1+Math.min(R,C.n-k);function monotone(a,b){if(a>b)return;work++;if(lambda*r.amp*C.w[a-lo]<g(a)){value+=lambda*runMass(C,r,a,b);return;}work++;if(lambda*r.amp*C.w[b-lo]>=g(b)){value+=sumG(C,R,a,b);return;}let L=a,H=b;while(H-L>1){const m=(L+H)>>1;work++;if(lambda*r.amp*C.w[m-lo]>=g(m))L=m;else H=m;}value+=sumG(C,R,a,L)+lambda*runMass(C,r,L+1,b);}
const plateau=Math.min(hi,C.n-R);monotone(lo,plateau);const a=Math.max(lo,plateau+1),b=Math.min(hi,C.n-3);monotone(a,b);for(let k=Math.max(a,b+1);k<=hi;k++){value+=Math.min(g(k),lambda*r.amp*C.w[k-lo]);work++;}return {value,work};}

function runOccupation(C,runs,E,R,mode="one"){let total=0,individual=0,work=0;for(const r of runs){work++;total+=r.a===0n?sumG(C,R,r.lo,r.hi):1;if(r.a!==0n){if(r.amp>E)individual++;continue;}if(r.amp<=E)continue;let a=r.lo,b=r.hi;if(E===0||r.amp*C.w[b-a]>E){individual+=sumG(C,R,a,b);continue;}let l=a,h=b;while(h-l>1){const m=(h+l)>>1;work++;if(r.amp*C.w[m-a]>E)l=m;else h=m;}individual+=sumG(C,R,a,l);}if(E===0)return {total,individual,collective:total,work,lambda:0};let best=individual,chosen=0;for(const factor of mode==="three"?[1,3,8]:[3]){const lam=factor*(R+1)/E;if(!Number.isFinite(lam))continue;let z=0;for(const r of runs){const q=dualRun(C,r,R,lam);z+=q.value;work+=q.work;}const lower=Math.max(0,Math.floor(z-lam*E-1e-10));if(lower>best){best=lower;chosen=lam;}}return {total,individual,collective:best,work,lambda:chosen};}

function observe17(C,L,c,mode,builder=buildRuns){const z=builder(C,L),m=zeroRunMass(C,z.runs),eps=c.tailBudget/c.T,lo=cutoff(C,Math.max(0,m-L.E),eps),hi=cutoff(C,m+L.E,eps),o=runOccupation(C,z.runs,L.E,lo,mode);return {runs:z.runs,m,lo,hi,E:L.E,...o,work:z.work+z.runs.length+lo+hi+o.work};}

function step17(C,L,c,s,mode,builder=buildRuns){const o=observe17(C,L,c,mode,builder),x=C.w[1],beta=chord(s.hop);L.work+=o.work;L.E=(1+beta*x/(1-x))*L.E+(o.lo<C.n?beta*o.m*C.w[o.lo+1]/(1-x):0);L.theta+=s.hop;L.cache=null;L.work+=2;const injections=[];for(const [domain,masks] of [["freq",s.freq],["pos",s.pos]])for(const mask of masks){const delta=chord(mask[2]);L.E*=1+delta*x;if(domain==="freq"&&mask[1]===0n){L.offsets.set(mask[0],(L.offsets.get(mask[0])??0)+mask[2]);L.cache=null;L.work++;continue;}const v=builder(C,L);let inj=0;for(const r of v.runs)inj+=maskRunMass(C,r,mask,domain);L.work+=v.work+v.runs.length;L.E+=delta*inj;injections.push({domain,depth:mask[0],value:inj});}L.E+=c.pruningBudget/c.T;L.work++;L.active=L.E<c.stopRadius;return {o,afterE:L.E,injections};}

function auditShadow(C,L){const S=symInit(C,new Map([...L.roots,...L.other].map(A=>[key(A),{...A}])),C.n);S.theta=L.theta;S.offsets=new Map(L.offsets);return symView(C,S).M;}

function auditRuns(C,L,runs){const B=auditShadow(C,L),m=new Map();for(const r of runs)for(let k=r.lo;k<=r.hi;k++){const A=atom(C,k,r.a,r.b,r.amp*C.w[k-r.lo],0);m.set(key(A),amp(A));}let err=0;for(const [k,A] of B){err+=Math.abs(amp(A)-(m.get(k)??0));m.delete(k);}for(const v of m.values())err+=v;ok(err<1e-9,"run magnitude identity "+err);return {B,err};}

function runAudit17(){let cases=0,steps=0,masks=0,dualChecks=0,maxMag=0,maxMass=0,maxMask=0,maxDual=0;for(const [p,n] of [[2,6],[3,4],[5,3],[2,31]]){const C=ctx(p,n),r=random(17012+p+n);for(let j=0;j<24;j++){const M=new Map();for(let i=0;i<1+j%5;i++){const l=Math.floor(r()*(n+1)),a=i%3===0?0n:BigInt(Math.floor(r()*p**Math.min(l,4))),b=BigInt(Math.floor(r()*p**Math.min(n-l,4)));add(M,atom(C,l,a,b,.4*r(),.3*r()));}const L=initRuns(C,M);for(let t=0;t<6;t++){L.theta+=.7*(r()-.5);const h=Math.floor(r()*(n+1));L.offsets.set(h,(L.offsets.get(h)??0)+.9*(r()-.5));L.cache=null;const z=buildRuns(C,L),q=auditRuns(C,L,z.runs);maxMag=Math.max(maxMag,q.err);const dm=Math.abs(zeroRunMass(C,z.runs)-zeroMass(C,q.B));maxMass=Math.max(maxMass,dm);ok(dm<1e-9,"mass identity");for(const domain of ["freq","pos"])for(let i=0;i<4;i++){const k=Math.floor(r()*(n+1)),a=BigInt(Math.floor(r()*p**Math.min(k,4))),mask=[k,a,.2],got=z.runs.reduce((s,x)=>s+maskRunMass(C,x,mask,domain),0);let want=0;for(const A of q.B.values())want+=amp(A)*Math.sqrt(maskFraction(C,A,mask,domain));maxMask=Math.max(maxMask,Math.abs(got-want));ok(Math.abs(got-want)<1e-9,"mask mass identity");masks++;}for(const R of [1,Math.min(8,n),n])for(const E of [.001,.02,.2]){const a=runOccupation(C,z.runs,E,R,"three"),b=occupation(C,q.B,E,R);ok(a.collective<=b.collective+1&&a.collective>=a.individual,"dual optimum compare");for(const lambda of [1,10,100,1000]){let got=0,want=0;for(const x of z.runs)got+=dualRun(C,x,R,lambda).value;for(const A of q.B.values())want+=Math.min(generatedWeight(C,A,R),lambda*amp(A));maxDual=Math.max(maxDual,Math.abs(got-want));ok(Math.abs(got-want)<1e-8,"dual geometric sum");dualChecks++;}}steps++;}cases++;}}return {scope:"GEOMETRIC_RUN_IDENTITIES",cases,steps,masks,dualChecks,maxMag,maxMass,maxMask,maxDual};}

function compare17(C,c,mode,builder=buildRuns,rootBuilder=roots15){let A=rootBuilder(C,c),L=initRuns(C,A),actual=0,activeActual=0,individual=0,collective=0,covered=0,tail=0,pruning=0,maxExcess=0,maxMag=0,trace=[];for(let t=0;t<c.T;t++){const s=schedule15(C,c,t);let Q=null;if(L.active){const pre={...L,offsets:new Map(L.offsets),cache:null};Q=step17(C,L,c,s,mode,builder);const q=auditRuns(C,pre,Q.o.runs);ok(coeffDist(A,q.B)<=Q.o.E+1e-9,"pre-step full shadow radius");maxMag=Math.max(maxMag,q.err);
covered++;collective+=Q.o.collective;individual+=Q.o.individual;}const B=baselineStep15(C,A,c,s);if(Q){const d=coeffDist(B.M,auditShadow(C,L));ok(d<=Q.afterE+1e-9&&B.cutoff>=Q.o.lo&&B.cutoff<=Q.o.hi&&B.generated>=Q.o.collective,"run trajectory bound "+JSON.stringify({d,E:Q.afterE,lo:Q.o.lo,hi:Q.o.hi,cutoff:B.cutoff,actual:B.generated,lower:Q.o.collective,t,n:C.n}));maxExcess=Math.max(maxExcess,d-Q.afterE);activeActual+=B.generated;trace.push({step:t,actual:B.generated,lower:Q.o.collective,individual:Q.o.individual,lo:Q.o.lo,hi:Q.o.hi,cutoff:B.cutoff,E:Q.afterE,error:d,runs:Q.o.runs.length});}A=B.M;actual+=B.generated;tail+=B.tail;pruning+=B.prune;ok(A.size<=c.hard,"audit cap");}const q=candidateForecast(C,rootBuilder(C,c),c),net=collective-L.work-q.modeledWork;return {p:C.p,n:C.n,seed:c.seed,kind:c.kind,family:c.family??null,T:c.T,mode,covered,actual,activeActual,individual,collective,ledgerWork:L.work,peakRuns:L.peakRuns,maxMag,maxExcess,finalRadius:L.E,tail,pruning,candidateWork:q.modeledWork,candidateError:q.error,net,admit:net>0&&q.error<=c.errorCap,trace};}

function campaign17(){const rows=[];for(const c of configs16())for(const mode of ["one","three"])rows.push(compare17(ctx(c.p,c.n),c,mode));return {scope:"GEOMETRIC_RUN_OCCUPANCY_LEDGER",rows};}

export {initRuns,buildRuns,runOccupation,maskRunMass,runAudit17,campaign17,compare17,step17};
