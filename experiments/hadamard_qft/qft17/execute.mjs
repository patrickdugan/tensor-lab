// One pass constructs the candidate endpoint and its error certificate together.
import {ctx,atom,add,gramNorm,dense,distance} from '../qft07/weyl_cells.mjs';
import {schedule15,baselineStep15,denseStep15} from '../qft15/ledger.mjs';
import {stableSplit,maskFraction,localPolar,candidateForecast} from '../qft15/candidate.mjs';
import {extraRoots} from './compiled.mjs';
function ok(v,m="assertion"){if(!v)throw Error(m);}

function valuation(C,a){if(a===0n)return C.n;let v=0;const p=BigInt(C.p);while(a%p===0n){a/=p;v++;}return v;}

function mul(a,b,c,d){return [a*c-b*d,a*d+b*c];}

function scale(A,c,d){const [re,im]=mul(A.re,A.im,c,d);return {...A,re,im};}

function amp(A){return Math.hypot(A.re,A.im);}

function mergeTerms(terms){const M=new Map();for(const A of terms)add(M,A);return M;}

function fixedExecute17(C,root,c,split=null){const q=split??stableSplit(C,root,c.switchCap),V=q.terms.map(x=>({...x})),weights=V.map(amp),T=c.T;let err=q.error,checks=0,generated=0;for(let t=0;t<T;t++){const s=schedule15(C,c,t);for(let i=0;i<V.length;i++){const A=V[i],theta=-s.hop*(C.n-valuation(C,A.a));let re=Math.cos(theta),im=Math.sin(theta);generated++;for(const [domain,masks] of [["freq",s.freq],["pos",s.pos]])for(const m of masks){const z=localPolar(maskFraction(C,A,m,domain),m[2]);err+=weights[i]*z.error;[re,im]=mul(re,im,z.re,z.im);checks++;}V[i]=scale(A,re,im);}}return {M:mergeTerms(V),terms:V.length,err,checks,generated,projections:q.projections,work:checks+generated+q.projections};}

function actualCandidateAudit17(){const rows=[];for(const x of [{p:2,n:255,seed:170201,T:64,rootCount:4,strength:.005,interval:8,K:32},{p:2,n:511,seed:170203,T:64,rootCount:4,strength:.002,interval:8,K:32},{p:3,n:127,seed:170207,T:32,rootCount:4,strength:.004,interval:8,K:32},{p:5,n:127,seed:170209,T:32,rootCount:4,strength:.004,interval:8,K:32},{p:2,n:7,seed:170211,T:16,rootCount:4,strength:.005,interval:4,K:32},{p:3,n:4,seed:170213,T:16,rootCount:4,strength:.004,interval:4,K:32}]){const c={kind:"phase",hard:512,stopRadius:2,tailBudget:.03,pruningBudget:.03,switchCap:.01,errorCap:.03,...x},C=ctx(c.p,c.n),root=extraRoots(C,c),q=fixedExecute17(C,root,c),forecast=candidateForecast(C,root,c);ok(q.work===forecast.modeledWork&&q.terms===forecast.K&&Math.abs(q.err-forecast.error)<1e-9,"candidate work and error");let A=root,full=C.N<=128n?dense(C,root):null,tail=0,pruning=0,generated=0;for(let t=0;t<c.T;t++){const s=schedule15(C,c,t),z=baselineStep15(C,A,c,s);A=z.M;tail+=z.tail;pruning+=z.prune;generated+=z.generated;if(full)full=denseStep15(C,full,s);}const D=new Map();for(const A0 of A.values())add(D,A0);for(const B of q.M.values())add(D,scale(B,-1,0));const gramDistance=gramNorm(C,D),denseError=full?distance(full,dense(C,q.M)):null;ok(gramDistance<=q.err+tail+pruning+1e-7,"candidate Gram bound");if(denseError!==null)ok(denseError<=q.err+1e-9,"candidate dense bound");rows.push({p:C.p,n:C.n,seed:c.seed,T:c.T,rootCount:root.size,baselineGenerated:generated,baselineTail:tail,baselinePruning:pruning,candidateTerms:q.terms,candidateGenerated:q.generated,candidateWork:q.work,errorBound:q.err,gramDistance,denseError});}return {scope:"ONE_PASS_CANDIDATE_EXECUTION_AND_ERROR_CHECK",rows};}

export {fixedExecute17,actualCandidateAudit17};
