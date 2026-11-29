// Cached interval geometry. Rebuild only when a new mask breakpoint appears.
import {ctx,atom,add,gramNorm} from '../qft07/weyl_cells.mjs';
import {configs16} from '../qft16/symbolic.mjs';
import {buildRuns,compare17} from './runs.mjs';
function ok(v,m="assertion"){if(!v)throw Error(m);}

function mul(a,b,c,d){return [a*c-b*d,a*d+b*c];}

function scale(A,c,d){const [re,im]=mul(A.re,A.im,c,d);return {...A,re,im};}

function random(seed){let s=seed>>>0;return()=>{s=(Math.imul(s,1664525)+1013904223)>>>0;return s/4294967296;};}

function amp(A){return Math.hypot(A.re,A.im);}

function compiledRuns(C,L){if(L.cache)return {runs:L.cache,work:0};let work=0;const signature=[...L.offsets.keys()].join(":");work+=L.offsets.size;if(!L.compiled||L.compiled.signature!==signature){const breaks=new Set(L.fixed);work+=L.fixed.length;for(const k of L.offsets.keys()){breaks.add(k);breaks.add(k+1);work++;}const bounds=[...breaks].filter(k=>k>=0&&k<=C.n+1).sort((a,b)=>a-b);work+=bounds.length*Math.ceil(Math.log2(Math.max(2,bounds.length)));const items=[];for(let i=0;i+1<bounds.length;i++){const k=bounds[i],hi=bounds[i+1]-1,groups=new Map();if(k>C.n)break;for(const A of L.roots){work++;if(A.l>k)continue;const b=A.b%C.P[C.n-k],id=String(b);let z=groups.get(id);if(!z){z={a:0n,b,lo:k,hi,rr:0,ri:0,dr:0,di:0};groups.set(id,z);}const v=C.w[k-A.l];if(A.l===k){z.rr+=v*A.re;z.ri+=v*A.im;}else{z.dr+=v*A.re;z.di+=v*A.im;}}for(const z of groups.values()){work++;if(z.rr||z.ri||z.dr||z.di)items.push(z);}}L.compiled={signature,items};}
const runs=L.other.map(A=>({a:A.a,b:A.b,lo:A.l,hi:A.l,amp:amp(A)}));work+=L.other.length;let prior=-1,u=0,v=0;for(const z of L.compiled.items){if(z.lo!==prior){const d=L.theta+(L.offsets.get(z.lo)??0);u=2*Math.sin(d/2)**2;v=Math.sin(d);prior=z.lo;work++;}const [re,im]=mul(z.dr,z.di,u,v),m=Math.hypot(z.rr+re,z.ri+im);work++;if(m>0)runs.push({a:0n,b:z.b,lo:z.lo,hi:z.hi,amp:m});}L.cache=runs;L.peakRuns=Math.max(L.peakRuns,runs.length);return {runs,work};}

function extraRoots(C,c){const M=new Map(),r=random(c.seed);for(let i=0;i<c.rootCount;i++){const l=1+(i%3),b=1n+BigInt(i%2)*C.P[C.n-l-1]+BigInt(i>>1)*C.P[Math.max(0,C.n-l-3)];add(M,atom(C,l,0n,b,.2+.3*r(),.3*(r()-.5)));}const q=gramNorm(C,M);ok(q>0,"root norm");const V=new Map();for(const A of M.values())add(V,scale(A,1/q,0));return V;}

function compiledAudit(){const rows=[],dev=configs16();for(const c of dev){const q=compare17(ctx(c.p,c.n),c,"one",compiledRuns);rows.push({group:"matched",rootCount:2,...q});}const fresh=[{p:2,n:255,seed:170201,T:64,rootCount:4,strength:.005,interval:8,K:32},{p:2,n:511,seed:170203,T:64,rootCount:4,strength:.002,interval:8,K:32},{p:3,n:127,seed:170207,T:32,rootCount:4,strength:.004,interval:8,K:32},{p:5,n:127,seed:170209,T:32,rootCount:4,strength:.004,interval:8,K:32}];for(const x of fresh){const c={kind:"phase",hard:512,stopRadius:2,tailBudget:.03,pruningBudget:.03,switchCap:.01,errorCap:.03,...x};for(const [mode,builder] of [["expanded_runs",buildRuns],["compiled_runs",compiledRuns]]){const q=compare17(ctx(c.p,c.n),c,"one",builder,extraRoots);rows.push({group:"new_roots",rootCount:c.rootCount,...q,mode});}}return {scope:"COMPILED_COLLISION_INTERVALS",rows};}

export {compiledRuns,extraRoots,compiledAudit};
