// Fixed multi-source packet candidate; scalar polar phase on arbitrary coset masks.
import {ctx,atom,add,project,prune,dense,distance,gramNorm} from '../qft07/weyl_cells.mjs';
import {roots15,schedule15,baselineStep15,denseStep15,occupation,ledgerInit} from './ledger.mjs';
function ok(v,m="assertion"){if(!v)throw Error(m);}

function key(A){return A.l+":"+A.a+":"+A.b;}

function valuation(C,a){if(a===0n)return C.n;let v=0;const p=BigInt(C.p);while(a%p===0n){a/=p;v++;}return v;}

function mul(a,b,c,d){return [a*c-b*d,a*d+b*c];}

function scale(A,c,d){const [re,im]=mul(A.re,A.im,c,d);return {...A,re,im};}

function random(seed){let s=seed>>>0;return()=>{s=(Math.imul(s,1664525)+1013904223)>>>0;return s/4294967296;};}

function amp(A){return Math.hypot(A.re,A.im);}

function collect(sources){const M=new Map();let entries=0,sourceMass=0;for(const S of sources)for(const A of S.values()){entries++;sourceMass+=amp(A);add(M,A);}return {M,entries,sourceMass};}

function generatedWeight(C,A,R){return 1+(A.a===0n?Math.min(R,C.n-A.l):0);}

function radialAt(C,S,theta,R){const out=new Map();let generated=0;const g=j=>[Math.cos(theta*j),-Math.sin(theta*j)];for(const A of S.values()){add(out,scale(A,...g(C.n-valuation(C,A.a===0n?C.P[A.l]:A.a))));generated++;if(A.a===0n)for(let j=1;j<=Math.min(R,C.n-A.l);j++){const k=C.n-A.l-j,B=project(C,A,A.l+j,0n),u=g(k),v=g(k+1);add(out,scale(B,u[0]-v[0],u[1]-v[1]));generated++;}}return {out,generated};}

function stableSplit(C,M,cap){let zMass=0;for(const A of M.values())if(A.a===0n&&A.l<C.n)zMass+=amp(A);let d=0;while(d<C.n&&zMass*C.w[d]>cap)d++;let terms=[],error=0,projections=0;for(const A of M.values()){if(A.a!==0n||A.l===C.n){terms.push({...A});continue;}let root={...A};const depth=Math.min(d,C.n-A.l);for(let r=0;r<depth;r++){let next;for(let k=0;k<C.p;k++){const B=project(C,root,root.l+1,BigInt(k)*C.P[root.l]);ok(B,"zero path");projections++;if(k===0)next=B;else terms.push(B);}root=next;}if(root.l===C.n)terms.push(root);else error+=amp(root);}ok(error<=cap+1e-12,"split budget");return {terms,error,projections,d};}

function maskFraction(C,A,mask,domain){const [h,a]=mask,l=domain==="freq"?A.l:C.n-A.l,b=domain==="freq"?A.a:A.b;if((a-b)%C.P[Math.min(h,l)]!==0n)return 0;if(h<=l)return 1;return C.w[h-l]**2;}

function localPolar(f,t){if(f===0)return {re:1,im:0,error:0};const c=Math.cos(t),s=Math.sin(t);if(f>=1)return {re:c,im:s,error:0};const re=1-f+f*c,im=f*s,r=Math.hypot(re,im),u=r>0?re/r:1,v=r>0?im/r:0;const error=Math.hypot(Math.sqrt(1-f)*Math.hypot(1-u,v),Math.sqrt(f)*Math.hypot(c-u,s-v));return {re:u,im:v,error};}

function candidateForecast(C,M,c){const q=stableSplit(C,M,c.switchCap),weights=q.terms.map(amp),steps=[];let error=q.error,maskChecks=0,partial=0;for(let t=0;t<c.T;t++){const s=schedule15(C,c,t);let local=0;for(const [domain,masks] of [["freq",s.freq],["pos",s.pos]])for(const m of masks)for(let i=0;i<q.terms.length;i++){const f=maskFraction(C,q.terms[i],m,domain),z=localPolar(f,m[2]);maskChecks++;partial+=f>0&&f<1;local+=weights[i]*z.error;}error+=local;steps.push({step:t,local,bound:error});}return {terms:q.terms,initialError:q.error,projections:q.projections,d:q.d,K:q.terms.length,generated:q.terms.length*c.T,maskChecks,partial,error,steps,modeledWork:q.projections+q.terms.length*c.T+maskChecks};}

function candidateStep(C,terms,s){return terms.map(A=>{ok(A.a!==0n||A.l===C.n,"radial scalar support");const theta=-s.hop*(C.n-valuation(C,A.a));let B=scale(A,Math.cos(theta),Math.sin(theta));for(const [domain,masks] of [["freq",s.freq],["pos",s.pos]])for(const m of masks){const z=localPolar(maskFraction(C,A,m,domain),m[2]);B=scale(B,z.re,z.im);}return B;});}

function mergeTerms(terms){const M=new Map();for(const A of terms)add(M,A);return M;}

function candidateAudit(C,c,ledger){let M=roots15(C,c),q=candidateForecast(C,M,c),V=q.terms.map(a=>({...a})),full=C.N<=128n?dense(C,M):null,tail=0,pruning=0,maxExcess=0,maxError=0,maxGramExcess=0;for(let t=0;t<c.T;t++){const s=schedule15(C,c,t),A=baselineStep15(C,M,c,s);M=A.M;tail+=A.tail;pruning+=A.prune;V=candidateStep(C,V,s);if(full){full=denseStep15(C,full,s);const error=distance(full,dense(C,mergeTerms(V)));maxError=Math.max(maxError,error);maxExcess=Math.max(maxExcess,error-q.steps[t].bound);ok(error<=q.steps[t].bound+1e-9,"candidate dense error");}}const D=new Map(M);for(const A of V)add(D,scale(A,-1,0));const dist=gramNorm(C,D);maxGramExcess=Math.max(0,dist-q.error-tail-pruning);ok(maxGramExcess<=1e-7,"candidate Gram vs baseline combined bound");const net=ledger.collective-q.modeledWork-ledger.ledgerWork,genOnly=ledger.collective-q.generated;return {p:C.p,n:C.n,kind:c.kind,family:c.family??null,seed:c.seed,T:c.T,shadowMode:c.shadowMode,shadowCovered:ledger.covered,baselineGenerated:ledger.actual,protectedGenerated:ledger.collective,ledgerWork:ledger.ledgerWork,K:q.K,generated:q.generated,maskChecks:q.maskChecks,partial:q.partial,projections:q.projections,d:q.d,initialError:q.initialError,stateError:q.error,modeledWork:q.modeledWork,net,genOnly,accurate:q.error<=c.errorCap,admit:net>0&&q.error<=c.errorCap,maxDenseExcess:full?maxExcess:null,maxDenseError:full?maxError:null,gramDistance:dist,maxGramExcess};}

function occupationAudit(){let cases=0,subsets=0,maxSlack=0,improved=0;for(const [p,n] of [[2,5],[3,4],[5,3]]){const C=ctx(p,n),r=random(19015+p);for(let k=0;k<32;k++){const M=new Map();for(let i=0;i<8;i++){const l=1+i%Math.min(n,3),b=BigInt(i)%C.P[n-l];add(M,atom(C,l,i%2===0?0n:1n,b,.02+.3*r(),.01*r()));}const a=[...M.values()],R=1+k%n,E=.01+.8*r(),z=occupation(C,M,E,R);let min=Infinity;for(let mask=0;mask<(1<<a.length);mask++){let loss=0,cost=0;for(let i=0;i<a.length;i++)if(mask&(1<<i)){cost+=amp(a[i]);loss+=generatedWeight(C,a[i],R);}if(cost<=E+1e-14){min=Math.min(min,z.total-loss);subsets++;}}ok(z.collective<=min&&z.collective>=z.individual,"collective subset certificate");maxSlack=Math.max(maxSlack,min-z.collective);improved+=z.collective>z.individual;cases++;}}const C=ctx(2,8),M=roots15(C,{kind:"cancel"}),sources=ledgerInit(M).sources.map(S=>radialAt(C,S,.37,8).out),raw=sources.reduce((s,S)=>s+S.size,0),merged=collect(sources).M;ok(raw>merged.size&&merged.size===2,"coherent cancellation control");return {scope:"COLLECTIVE_OCCUPANCY_EXHAUSTIVE_SUBSETS",cases,subsets,improved,maxSlack,cancellation:{rawSourceTerms:raw,mergedTerms:merged.size}};}

function candidateCampaign(ledgerRows){const rows=[];for(const x of ledgerRows.filter(r=>r.shadowMode==="track")){const c={seed:x.seed,kind:x.kind,family:x.family,T:x.T,K:x.K,hard:512,shadowCap:x.shadowCap,shadowMode:x.shadowMode,stopRadius:2,tailBudget:.03,pruningBudget:.03,switchCap:.01,errorCap:.03,strength:0,interval:4};if(x.kind!=="prior"){const config={"2:6:cancel":[.02,4],"3:4:cancel":[.03,4],"5:3:phase":[.02,4],"2:31:cancel":[.004,8],"2:127:phase":[.005,8],"3:127:cancel":[.005,8]}[x.p+":"+x.n+":"+x.kind];ok(config,"config");[c.strength,c.interval]=config;}rows.push(candidateAudit(ctx(x.p,x.n),c,x));}return {scope:"FIXED_PACKET_POLAR_CANDIDATE_AND_NET_ADMISSION",rows,occupation:occupationAudit()};}

export {stableSplit,maskFraction,localPolar,candidateForecast,candidateAudit,occupationAudit,candidateCampaign};
