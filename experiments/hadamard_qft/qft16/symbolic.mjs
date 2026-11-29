// HAD-QFT-16: symbolic phase-prefix coefficient certificate, bounded omitted shadow mass.
import {ctx,atom,add,radial,dense,distance,gramNorm,phaseMask} from '../qft07/weyl_cells.mjs';
import {roots15,schedule15,baselineStep15,denseStep15,occupation} from '../qft15/ledger.mjs';
import {maskFraction,candidateForecast} from '../qft15/candidate.mjs';
function ok(v,m="assertion"){if(!v)throw Error(m);}

function valuation(C,a){if(a===0n)return C.n;let v=0;const p=BigInt(C.p);while(a%p===0n){a/=p;v++;}return v;}

function mul(a,b,c,d){return [a*c-b*d,a*d+b*c];}

function scale(A,c,d){const [re,im]=mul(A.re,A.im,c,d);return {...A,re,im};}

function random(seed){let s=seed>>>0;return()=>{s=(Math.imul(s,1664525)+1013904223)>>>0;return s/4294967296;};}

function amp(A){return Math.hypot(A.re,A.im);}

function chord(t){return 2*Math.abs(Math.sin(t/2));}

function zeroMass(C,M){let s=0;for(const A of M.values())if(A.a===0n&&A.l<C.n)s+=amp(A);return s;}

function cutoff(C,m,eps){let R=0;while(R<C.n&&2*m*C.w[R+1]>eps)R++;return R;}

function coeffDist(A,B){let s=0;for(const [k,a] of A){const b=B.get(k);s+=Math.hypot(a.re-(b?.re??0),a.im-(b?.im??0));}for(const [k,b] of B)if(!A.has(k))s+=amp(b);return s;}

function symInit(C,M,D){let tail=0;const roots=[...M.values()].map(a=>({...a})),depths=new Set();let visits=0;for(const A of roots){if(A.a!==0n){depths.add(valuation(C,A.a));continue;}const r=Math.min(D,C.n-A.l);for(let k=A.l;k<=A.l+r;k++)depths.add(k);if(r<C.n-A.l)tail+=2*amp(A)*C.w[r+1]/(1-C.w[1]);visits+=r+1;}return {roots,D,tail,depths:[...depths].sort((a,b)=>a-b),offsets:new Map(),theta:0,cache:null,E:0,work:visits+depths.size,active:true};}

function symView(C,L){if(L.cache)return {M:L.cache,work:0};const depths=L.depths,phases=new Map();let work=0;let off=0;const masks=[...L.offsets.entries()].sort((a,b)=>a[0]-b[0]);work+=masks.length*Math.ceil(Math.log2(Math.max(2,masks.length)));let j=0;for(const k of depths){while(j<masks.length&&masks[j][0]<=k){off+=masks[j++][1];work++;}const t=-L.theta*(C.n-k)+off;phases.set(k,[Math.cos(t),Math.sin(t)]);work++;}const M=new Map();for(const A of L.roots){if(A.a!==0n){add(M,scale(A,...phases.get(valuation(C,A.a))));work++;continue;}const u=phases.get(A.l);add(M,scale(A,...u));work++;for(let r=1;r<=Math.min(L.D,C.n-A.l);r++){const k=A.l+r,x=phases.get(k),y=phases.get(k-1),b=atom(C,k,0n,A.b,A.re,A.im);add(M,scale(b,C.w[r]*(x[0]-y[0]),C.w[r]*(x[1]-y[1])));work++;}}L.cache=M;return {M,work};}

function symRadial(C,L,t){L.theta+=t;L.cache=null;}

function symZeroMask(C,L,h,t){L.offsets.set(h,(L.offsets.get(h)??0)+t);L.cache=null;}

function symObservation(C,L,eps){const z=symView(C,L),M=z.M,E=L.E+L.tail,m=zeroMass(C,M),lo=cutoff(C,Math.max(0,m-E),eps),hi=cutoff(C,m+E,eps),o=occupation(C,M,E,lo);return {M,E,lo,hi,centerMass:m,work:z.work+M.size+lo+hi+o.work,...o};}

function symStep(C,L,c,s){const eps=c.tailBudget/c.T,o=symObservation(C,L,eps),x=C.w[1],beta=chord(s.hop);L.work+=o.work;const m=o.centerMass+L.tail;L.E=(1+beta*x/(1-x))*L.E+(o.lo<C.n?beta*m*C.w[o.lo+1]/(1-x):0);symRadial(C,L,s.hop);L.work+=2;for(const mask of s.freq){const d=chord(mask[2]);L.E*=1+d*x;if(mask[1]===0n){symZeroMask(C,L,mask[0],mask[2]);L.work++;continue;}const v=symView(C,L);L.work+=v.work;let inj=0;for(const A of v.M.values()){const f=maskFraction(C,A,mask,"freq");inj+=amp(A)*Math.sqrt(f);L.work++;}L.E+=d*(inj+L.tail);}for(const mask of s.pos){const d=chord(mask[2]);L.E*=1+d*x;const v=symView(C,L);L.work+=v.work;let inj=0;for(const A of v.M.values()){const f=maskFraction(C,A,mask,"pos");inj+=amp(A)*Math.sqrt(f);L.work++;}L.E+=d*(inj+L.tail);}L.E+=c.pruningBudget/c.T;L.work++;const z=symView(C,L);L.work+=z.work;L.active=L.E+L.tail<c.stopRadius;return {o,M:z.M,afterE:L.E+L.tail};}

function exactSymbolic(C,L){const S={...L,D:C.n,depths:Array.from({length:C.n+1},(_,k)=>k),cache:null};return symView(C,S).M;}

function symbolicAudit(C,c,D){let A=roots15(C,c),L=symInit(C,A,D),full=C.N<=128n?dense(C,A):null,actual=0,activeActual=0,individual=0,collective=0,covered=0,peak=A.size,pruned=0,tail=0,pruning=0,maxExcess=0,maxPrefixExcess=0,maxDenseExcess=0,trace=[];for(let t=0;t<c.T;t++){const s=schedule15(C,c,t);let Q=null;if(L.active){const o=symObservation(C,L,c.tailBudget/c.T),e=coeffDist(A,o.M);ok(e<=o.E+1e-9,"pre symbolic error "+JSON.stringify({e,E:o.E,t,p:C.p,n:C.n,kind:c.kind,D}));Q=symStep(C,L,c,s);maxExcess=Math.max(maxExcess,e-Q.o.E);individual+=Q.o.individual;collective+=Q.o.collective;covered++;}const B=baselineStep15(C,A,c,s);if(Q){const ex=coeffDist(B.M,Q.M);ok(ex<=Q.afterE+1e-9&&B.cutoff>=Q.o.lo&&B.cutoff<=Q.o.hi&&B.generated>=Q.o.collective,"symbolic bound "+JSON.stringify({ex,E:Q.afterE,cutoff:B.cutoff,lo:Q.o.lo,hi:Q.o.hi,t,p:C.p,n:C.n,kind:c.kind,D}));const Z=exactSymbolic(C,L),z=coeffDist(Z,Q.M);maxPrefixExcess=Math.max(maxPrefixExcess,z-L.tail);ok(z<=L.tail+1e-9,"symbolic prefix tail");maxExcess=Math.max(maxExcess,ex-Q.afterE);activeActual+=B.generated;trace.push({step:t,actual:B.generated,collective:Q.o.collective,individual:Q.o.individual,center:Q.o.M.size,lo:Q.o.lo,hi:Q.o.hi,cutoff:B.cutoff,E:Q.o.E,afterE:Q.afterE,error:ex});}actual+=B.generated;A=B.M;tail+=B.tail;pruning+=B.prune;pruned+=B.pruned;peak=Math.max(peak,B.peak);if(full){full=denseStep15(C,full,s);const e=distance(full,dense(C,A));maxDenseExcess=Math.max(maxDenseExcess,e-tail-pruning);ok(e<=tail+pruning+1e-9,"dense baseline");}ok(A.size<=c.hard,"audit hard cap");}const q=candidateForecast(C,roots15(C,c),c),net=collective-L.work-q.modeledWork;return {p:C.p,n:C.n,seed:c.seed,kind:c.kind,family:c.family??null,T:c.T,D,K:c.K,completed:c.T,covered,actual,activeActual,individual,collective,ledgerWork:L.work,shadowTail:L.tail,finalRadius:L.E+L.tail,pruned,peak,maxExcess,maxPrefixExcess,maxDenseExcess:full?maxDenseExcess:null,tail,pruning,candidateAtoms:q.K,candidateGenerated:q.generated,candidateWork:q.modeledWork,candidateError:q.error,net,admit:net>0&&q.error<=c.errorCap,trace};}

function primitive16(){const rows=[];for(const [p,n] of [[2,5],[3,3],[5,2]]){const C=ctx(p,n),r=random(16257+p);for(let j=0;j<20;j++){const M=new Map();for(let i=0;i<1+j%5;i++){const l=Math.floor(r()*(n+1)),a=i%2===0?0n:BigInt(Math.floor(r()*Number(C.P[l]))),b=BigInt(Math.floor(r()*Number(C.P[n-l])));add(M,atom(C,l,a,b,.3*r(),.2*r()));}const L=symInit(C,M,Math.floor(j%Math.max(1,n))),Z=symInit(C,M,n);let exact=new Map(M),err=0,tailEx=0;for(let t=0;t<8;t++){const h=.2*(r()-.5),k=Math.floor(r()*(n+1)),angle=.5*(r()-.5);exact=phaseMask(C,radial(C,exact,h).out,k,0n,angle);symRadial(C,L,h);symZeroMask(C,L,k,angle);symRadial(C,Z,h);symZeroMask(C,Z,k,angle);err=Math.max(err,coeffDist(exact,symView(C,Z).M));tailEx=Math.max(tailEx,coeffDist(symView(C,L).M,symView(C,Z).M)-L.tail);ok(err<1e-9&&tailEx<1e-9,"symbolic diagonal identity");}rows.push({p,n,j,D:L.D,err,tailEx});}}return {scope:"SYMBOLIC_DIAGONAL_COEFFICIENT_IDENTITY",cases:rows.length,rows,maxError:Math.max(...rows.map(x=>x.err)),maxTailExcess:Math.max(...rows.map(x=>x.tailEx))};}

function configs16(){return [{p:2,n:6,kind:"cancel",T:16,strength:.02,interval:4,K:12},{p:3,n:4,kind:"cancel",T:16,strength:.03,interval:4,K:12},{p:5,n:3,kind:"phase",T:16,strength:.02,interval:4,K:12},{p:2,n:31,kind:"cancel",T:32,strength:.004,interval:8,K:16},{p:2,n:127,kind:"phase",T:32,strength:.005,interval:8,K:24},{p:3,n:127,kind:"cancel",T:32,strength:.005,interval:8,K:24},{p:2,n:6,kind:"prior",family:"mixed",seed:71011,T:16,K:16},{p:3,n:3,kind:"prior",family:"mixed",seed:71017,T:16,K:12},{p:2,n:31,kind:"prior",family:"mixed",seed:71023,T:16,K:32},{p:2,n:127,kind:"prior",family:"localized",seed:71029,T:16,K:32},{p:3,n:31,kind:"prior",family:"broad",seed:71031,T:16,K:32},{p:2,n:127,kind:"prior",family:"alternating_depth",seed:71037,T:16,K:32}].map(x=>({seed:41,hard:512,stopRadius:2,tailBudget:.03,pruningBudget:.03,switchCap:.01,errorCap:.03,...x}));}

function campaign16(){const rows=[];for(const c of configs16())for(const D of [...new Set([Math.min(c.n,16),Math.min(c.n,32)])])rows.push(symbolicAudit(ctx(c.p,c.n),c,D));return {scope:"SYMBOLIC_PREFIX_LEDGER",rows};}

export {symInit,symView,symRadial,symZeroMask,exactSymbolic,symObservation,symStep,primitive16,configs16,symbolicAudit,campaign16};
