// HAD-QFT-15: multi-source sparse shadow ledger with adaptive cutoff interval and L1 pruning uncertainty.
import {ctx,atom,add,project,fftAtom,fft,phaseMask,prune,initial,dense,dft,distance,gramNorm} from '../qft07/weyl_cells.mjs';
import {lazyRadial} from '../qft07/lazy_radial.mjs';
function ok(v,m="assertion"){if(!v)throw Error(m);}

function key(A){return A.l+":"+A.a+":"+A.b;}

function valuation(C,a){if(a===0n)return C.n;let v=0;const p=BigInt(C.p);while(a%p===0n){a/=p;v++;}return v;}

function mul(a,b,c,d){return [a*c-b*d,a*d+b*c];}

function scale(A,c,d){const [re,im]=mul(A.re,A.im,c,d);return {...A,re,im};}

function denseMask(C,x,l,a,t){let z=x.slice(),m=Number(C.P[l]),r=Number(a),c=Math.cos(t),d=Math.sin(t);for(let j=r;j<x.length/2;j+=m){z[2*j]=c*x[2*j]-d*x[2*j+1];z[2*j+1]=d*x[2*j]+c*x[2*j+1];}return z;}

function random(seed){let s=seed>>>0;return()=>{s=(Math.imul(s,1664525)+1013904223)>>>0;return s/4294967296;};}

function maskAt(C,r,l){let a=0n;for(let j=0;j<l;j++)a+=BigInt(Math.floor(r()*C.p))*C.P[j];return a;}

function scheduleLong(C,t,seed,family){const r=random((seed+Math.imul(t+1,2654435761))>>>0);const list=[];for(let i=0;i<3;i++){let l=family==="localized"?Math.max(1,C.n-i):family==="mixed"?Math.max(1,Math.min(C.n,1+Math.floor(r()*Math.min(C.n,5)))):Math.max(1,Math.min(C.n,1+i%2));const a=maskAt(C,r,l),theta=(r()<.5?-1:1)*(.25+1.2*r());list.push([l,a,theta]);}return {hop:.15+.4*r(),freq:list[0],pos:list[1],point:list[2]};}

function scheduler11(C,t,seed,family){if(family!=="alternating_depth")return scheduleLong(C,t,seed,family);const r=random((seed+Math.imul(t+1,2654435761))>>>0),depths=[1,Math.max(1,Math.floor(C.n/2)),C.n],list=[];for(let i=0;i<3;i++){const l=depths[(t+i)%3],a=maskAt(C,r,l),theta=(r()<.5?-1:1)*(.25+1.2*r());list.push([l,a,theta]);}return {hop:.15+.4*r(),freq:list[0],pos:list[1],point:list[2]};}

function chord(t){return 2*Math.abs(Math.sin(t/2));}

function amp(A){return Math.hypot(A.re,A.im);}

function collect(sources){const M=new Map();let entries=0,sourceMass=0;for(const S of sources)for(const A of S.values()){entries++;sourceMass+=amp(A);add(M,A);}return {M,entries,sourceMass};}

function zeroMass(C,M){let s=0;for(const A of M.values())if(A.a===0n&&A.l<C.n)s+=amp(A);return s;}

function cutoff(C,m,eps){let R=0;while(R<C.n&&2*m*C.w[R+1]>eps)R++;return R;}

function coeffDist(A,B){let s=0;for(const [k,a] of A){const b=B.get(k);s+=Math.hypot(a.re-(b?.re??0),a.im-(b?.im??0));}for(const [k,b] of B)if(!A.has(k))s+=amp(b);return s;}

function generatedWeight(C,A,R){return 1+(A.a===0n?Math.min(R,C.n-A.l):0);}

function occupation(C,M,E,R){let total=0,individual=0;const items=[];for(const A of M.values()){const a=amp(A),g=generatedWeight(C,A,R);total+=g;if(a>E)individual+=g;items.push({a,g,k:key(A)});}items.sort((a,b)=>b.g/b.a-a.g/a.a||(a.k<b.k?-1:a.k>b.k?1:0));let rem=E,loss=0;for(const x of items){if(rem>=x.a){rem-=x.a;loss+=x.g;}else{loss+=x.g*rem/x.a;break;}}const collective=Math.max(individual,Math.max(0,Math.floor(total-loss+1e-12)));return {total,individual,collective,work:items.length*(1+Math.ceil(Math.log2(Math.max(2,items.length))))};}

function radialAt(C,S,theta,R){const out=new Map();let generated=0;const g=j=>[Math.cos(theta*j),-Math.sin(theta*j)];for(const A of S.values()){add(out,scale(A,...g(C.n-valuation(C,A.a===0n?C.P[A.l]:A.a))));generated++;if(A.a===0n)for(let j=1;j<=Math.min(R,C.n-A.l);j++){const k=C.n-A.l-j,B=project(C,A,A.l+j,0n),u=g(k),v=g(k+1);add(out,scale(B,u[0]-v[0],u[1]-v[1]));generated++;}}return {out,generated};}

function trimLedger(sources,cap){const {M,entries,sourceMass}=collect(sources),a=[...M.values()].sort((a,b)=>amp(b)-amp(a)||(key(a)<key(b)?-1:key(a)>key(b)?1:0)),keep=new Set(a.slice(0,cap).map(key));let dropped=0;for(const x of a.slice(cap))dropped+=amp(x);for(const S of sources)for(const k of S.keys())if(!keep.has(k))S.delete(k);return {M:collect(sources).M,dropped,entries,sourceMass,work:3*entries+a.length*Math.ceil(Math.log2(Math.max(2,a.length)))};}

function ledgerInit(M){return {sources:[...M.values()].map(a=>new Map([[key(a),{...a}]])),E:0,active:true,work:0,peak:M.size,trim:0,sourceEntries:M.size};}

function inspect15(C,L,eps){const {M,entries,sourceMass}=collect(L.sources),mass=zeroMass(C,M),lo=cutoff(C,Math.max(0,mass-L.E),eps),hi=cutoff(C,mass+L.E,eps),o=occupation(C,M,L.E,lo);return {M,entries,sourceMass,mass,lo,hi,E:L.E,...o,work:entries+2*M.size+lo+hi+o.work};}

function ledgerStep(C,L,c,s){const eps=c.tailBudget/c.T,obs=inspect15(C,L,eps),beta=chord(s.hop),x=C.w[1];L.work+=obs.work;let inject=0;for(const A of obs.M.values())if(A.a===0n)for(let j=obs.lo+1;j<=Math.min(obs.hi,C.n-A.l);j++){inject+=amp(A)*beta*C.w[j];L.work++;}L.E=(1+beta*x/(1-x))*L.E+inject;L.sources=L.sources.map(S=>{const z=radialAt(C,S,s.hop,obs.lo);L.work+=z.generated;return z.out;});function trim(){const q=trimLedger(L.sources,c.shadowCap);L.E+=q.dropped;L.trim+=q.dropped;L.work+=q.work;L.peak=Math.max(L.peak,q.M.size);L.sourceEntries=Math.max(L.sourceEntries,q.entries);}
trim();for(const mask of s.freq){L.E*=1+chord(mask[2])*x;L.sources=L.sources.map(S=>{L.work+=S.size;return phaseMask(C,S,...mask);});trim();}
for(const mask of s.pos){const d=chord(mask[2]);L.E*=1+d*x;if(c.shadowMode==="ignore_position"){const q=collect(L.sources);L.work+=q.entries;for(const A of q.M.values()){const a=fftAtom(C,A,-1),z=project(C,a,mask[0],mask[1]);L.work++;if(z)L.E+=d*amp(z);}}else L.sources=L.sources.map(S=>{L.work+=2*S.size;const Q=phaseMask(C,fft(C,S,-1),...mask);L.work+=Q.size;return fft(C,Q,1);});trim();}
L.E+=c.pruningBudget/c.T;if(L.E>=c.stopRadius)L.active=false;const end=collect(L.sources);return {obs,end,inject,afterE:L.E};}

function roots15(C,c){if(c.kind==="prior")return fft(C,initial(C),1);const M=new Map(),l=Math.min(1,C.n-1),b=1n% C.P[C.n-l],b2=b+C.P[C.n-l-1],w=1/Math.sqrt(2);add(M,atom(C,l,0n,b,w,0));add(M,atom(C,l,0n,b2,c.kind==="cancel"?-w:0,c.kind==="cancel"?0:w));return M;}

function schedule15(C,c,t){if(c.kind==="prior"){const s=scheduler11(C,t,c.seed,c.family);return {hop:s.hop,freq:[s.freq],pos:[s.pos,s.point]};}const depth=Math.min(C.n,2+t%Math.max(1,C.n-1)),a=1n%C.P[depth],freq=[[depth,a,c.strength*(t%2===0?1:-1)],[Math.min(C.n,2+t%3),0n,c.strength/3]],pos=t%c.interval===0?[[C.n,(3n+BigInt(t%C.p)*C.P[C.n-1])%C.N,c.strength]]:[];return {hop:c.strength*(1+t%5)/5,freq,pos};}

function baselineStep15(C,M,c,s){const R=lazyRadial(C,M,s.hop,c.tailBudget/c.T);let V=R.out;for(const mask of s.freq)V=phaseMask(C,V,...mask);for(const mask of s.pos)V=fft(C,phaseMask(C,fft(C,V,-1),...mask),1);const q=prune(V,c.K,c.pruningBudget/c.T);return {M:q.out,generated:R.generated,cutoff:R.cutoff,tail:R.bound,prune:q.bound,pruned:q.removed,peak:Math.max(R.out.size,V.size,q.out.size)};}

function denseStep15(C,x,s){let y=x.slice();for(let i=0;i<y.length/2;i++){const a=-s.hop*(C.n-valuation(C,BigInt(i))),[u,v]=mul(y[2*i],y[2*i+1],Math.cos(a),Math.sin(a));y[2*i]=u;y[2*i+1]=v;}for(const z of s.freq)y=denseMask(C,y,...z);for(const z of s.pos)y=dft(denseMask(C,dft(y,-1),...z),1);return y;}

function verifyLedger15(C,c){let A=roots15(C,c),L=ledgerInit(A),full=C.N<=128n?dense(C,A):null,tail=0,pruning=0,actual=0,individual=0,collective=0,covered=0,checked=0,pruned=0,maxExcess=0,maxDenseExcess=0,peak=A.size,activeActual=0,trace=[];for(let t=0;t<c.T;t++){const s=schedule15(C,c,t);let Q=null;if(L.active){const q=inspect15(C,L,c.tailBudget/c.T),e=coeffDist(A,q.M);ok(e<=L.E+1e-9,"pre coefficient radius");Q=ledgerStep(C,L,c,s);maxExcess=Math.max(maxExcess,e-Q.obs.E);individual+=Q.obs.individual;collective+=Q.obs.collective;covered++;}const B=baselineStep15(C,A,c,s);if(Q){ok(B.cutoff>=Q.obs.lo&&B.cutoff<=Q.obs.hi,"cutoff interval "+JSON.stringify({lo:Q.obs.lo,hi:Q.obs.hi,actual:B.cutoff}));ok(B.generated>=Q.obs.collective,"occupancy lower");const e=coeffDist(B.M,Q.end.M);maxExcess=Math.max(maxExcess,e-Q.afterE);ok(e<=Q.afterE+1e-9,"post coefficient radius "+JSON.stringify({e,E:Q.afterE,t,p:C.p,n:C.n,kind:c.kind}));activeActual+=B.generated;trace.push({step:t,individual:Q.obs.individual,collective:Q.obs.collective,actual:B.generated,center:Q.obs.M.size,entries:Q.obs.entries,lo:Q.obs.lo,hi:Q.obs.hi,actualCutoff:B.cutoff,E:Q.obs.E,afterE:Q.afterE,actualError:e,pruned:B.pruned});}A=B.M;actual+=B.generated;tail+=B.tail;pruning+=B.prune;pruned+=B.pruned;peak=Math.max(peak,B.peak);checked++;if(full){full=denseStep15(C,full,s);const e=distance(full,dense(C,A));maxDenseExcess=Math.max(maxDenseExcess,e-tail-pruning);ok(e<=tail+pruning+1e-9,"dense vector certificate");}if(A.size>c.hard)break;}const norm=gramNorm(C,A);ok(Math.abs(norm-1)<=tail+pruning+1e-8&&tail<=c.tailBudget+1e-9&&pruning<=c.pruningBudget+1e-9,"baseline norm");return {p:C.p,n:C.n,kind:c.kind,family:c.family??null,seed:c.seed,T:c.T,K:c.K,shadowCap:c.shadowCap,shadowMode:c.shadowMode,completed:checked,covered,pruned,peak,actual,activeActual,individual,collective,ledgerWork:L.work,shadowPeak:L.peak,sourceEntriesPeak:L.sourceEntries,shadowDropped:L.trim,finalRadius:L.E,maxExcess,maxDenseExcess:full?maxDenseExcess:null,tail,pruning,trace};}

function audit15(){const rows=[];for(const x of [{p:2,n:6,kind:"cancel",T:16,strength:.02,interval:4,K:12},{p:3,n:4,kind:"cancel",T:16,strength:.03,interval:4,K:12},{p:5,n:3,kind:"phase",T:16,strength:.02,interval:4,K:12},{p:2,n:31,kind:"cancel",T:32,strength:.004,interval:8,K:16},{p:2,n:127,kind:"phase",T:32,strength:.005,interval:8,K:24},{p:3,n:127,kind:"cancel",T:32,strength:.005,interval:8,K:24},{p:2,n:6,kind:"prior",family:"mixed",seed:71011,T:16,K:16},{p:3,n:3,kind:"prior",family:"mixed",seed:71017,T:16,K:12},{p:2,n:31,kind:"prior",family:"mixed",seed:71023,T:16,K:32},{p:2,n:127,kind:"prior",family:"localized",seed:71029,T:16,K:32},{p:3,n:31,kind:"prior",family:"broad",seed:71031,T:16,K:32},{p:2,n:127,kind:"prior",family:"alternating_depth",seed:71037,T:16,K:32}])for(const shadowMode of ["track","ignore_position"]){const c={seed:41,hard:512,shadowCap:32,stopRadius:2,tailBudget:.03,pruningBudget:.03,...x,shadowMode};rows.push(verifyLedger15(ctx(c.p,c.n),c));}return {scope:"MULTIROOT_SPARSE_COEFFICIENT_LEDGER",rows};}

export {occupation,roots15,schedule15,baselineStep15,denseStep15,ledgerInit,inspect15,ledgerStep,verifyLedger15,audit15};
