// HAD-QFT-16: phase-aware omitted mass via reverse support intervals; no ambient enumeration.
import {ctx,atom,add} from '../qft07/weyl_cells.mjs';
import {roots15,schedule15,baselineStep15,occupation} from '../qft15/ledger.mjs';
import {maskFraction,candidateForecast} from '../qft15/candidate.mjs';
import {symInit,symView,symRadial,symZeroMask,exactSymbolic,configs16} from './symbolic.mjs';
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

function tailRange(C,A,D,mask=null,domain=null){const m=C.n-A.l;let a=D+1,b=m;if(a>b||A.a!==0n)return [];if(!mask)return [{a,b,power:1,offset:0}];const [h,res]=mask;if(domain==="freq"){if(res!==0n){b=Math.min(b,valuation(C,res)-A.l);return a>b?[]:[{a,b,power:0,offset:h-A.l}];}const k=h-A.l,rs=[];if(a<=Math.min(b,k-1))rs.push({a,b:Math.min(b,k-1),power:0,offset:k});if(Math.max(a,k)<=b)rs.push({a:Math.max(a,k),b,power:1,offset:0});return rs;}if(domain!=="pos")throw Error("domain");if((res-A.b)%C.P[h]!==0n)a=Math.max(a,m-valuation(C,res-A.b));if(a>b)return [];const k=m-h,rs=[];if(a<=Math.min(b,k))rs.push({a,b:Math.min(b,k),power:1,offset:0});if(Math.max(a,k+1)<=b)rs.push({a:Math.max(a,k+1),b,power:2,offset:-k});return rs;}

function rangeMass(x,z){const count=z.b-z.a+1;if(z.power===0)return count*x**z.offset;const ratio=x**z.power;return x**(z.power*z.a+z.offset)*(-Math.expm1(count*Math.log(ratio)))/(1-ratio);}

function phaseTail(C,L,mask=null,domain=null){let total=0,work=0;const x=C.w[1],beta=chord(L.theta);for(const A of L.roots){work++;for(const z of tailRange(C,A,L.D,mask,domain)){work++;let q=beta*rangeMass(x,z);for(const [k,theta] of L.offsets){work++;const r=k-A.l;if(r>=z.a&&r<=z.b)q+=(chord(L.theta+theta)-beta)*x**(z.power*r+z.offset);}total+=amp(A)*Math.max(0,q);}}return {bound:total,work};}

function fastSymObservation(C,L,eps){const z=symView(C,L),t=phaseTail(C,L),M=z.M,E=L.E+t.bound,m=zeroMass(C,M),lo=cutoff(C,Math.max(0,m-E),eps),hi=cutoff(C,m+E,eps),o=occupation(C,M,E,lo);return {M,E,lo,hi,centerMass:m,tail:t.bound,work:z.work+t.work+M.size+lo+hi+o.work,...o};}

function fastSymStep(C,L,c,s){const o=fastSymObservation(C,L,c.tailBudget/c.T),x=C.w[1],beta=chord(s.hop);L.work+=o.work;const m=o.centerMass+o.tail;L.E=(1+beta*x/(1-x))*L.E+(o.lo<C.n?beta*m*C.w[o.lo+1]/(1-x):0);symRadial(C,L,s.hop);L.work+=2;for(const [domain,masks] of [["freq",s.freq],["pos",s.pos]])for(const mask of masks){const d=chord(mask[2]);L.E*=1+d*x;if(domain==="freq"&&mask[1]===0n){symZeroMask(C,L,mask[0],mask[2]);L.work++;continue;}const v=symView(C,L),tail=phaseTail(C,L,mask,domain);L.work+=v.work+tail.work;let inj=0;for(const A of v.M.values()){inj+=amp(A)*Math.sqrt(maskFraction(C,A,mask,domain));L.work++;}L.E+=d*(inj+tail.bound);}L.E+=c.pruningBudget/c.T;L.work++;const z=symView(C,L),tail=phaseTail(C,L);L.work+=z.work+tail.work;L.active=L.E+tail.bound<c.stopRadius;return {o,M:z.M,afterE:L.E+tail.bound,tail:tail.bound};}

function tailAudit(){let count=0,maxExcess=0,maxBound=0;for(const [p,n] of [[2,5],[3,3],[5,2]]){const C=ctx(p,n),r=random(17713+p);for(let j=0;j<24;j++){const M=new Map();for(let i=0;i<1+j%4;i++){const l=Math.floor(r()*(n+1)),b=BigInt(Math.floor(r()*Number(C.P[n-l])));add(M,atom(C,l,0n,b,.4*r(),.2*r()));}const L=symInit(C,M,j%Math.max(1,n));for(let t=0;t<4;t++){symRadial(C,L,.4*(r()-.5));symZeroMask(C,L,Math.floor(r()*(n+1)),.9*(r()-.5));}const A=exactSymbolic(C,L),B=symView(C,L).M,D=new Map();for(const x of A.values())add(D,x);for(const x of B.values())add(D,scale(x,-1,0));for(const domain of ["freq","pos"])for(let h=0;h<=n;h++)for(let a=0n;a<C.P[h];a++){const mask=[h,a,.4],z=phaseTail(C,L,mask,domain);let actual=0;for(const x of D.values())actual+=amp(x)*Math.sqrt(maskFraction(C,x,mask,domain));ok(actual<=z.bound+1e-10,"tail projected bound");maxExcess=Math.max(maxExcess,actual-z.bound);maxBound=Math.max(maxBound,z.bound);count++;}const z=phaseTail(C,L);ok(coeffDist(A,B)<=z.bound+1e-10,"phase tail bound");}}return {scope:"MASK_REVERSE_SUPPORT_TAIL_GEOMETRY",checks:count,maxExcess,maxBound};}

function refinedAudit(C,c,D){let A=roots15(C,c),L=symInit(C,A,D),actual=0,collective=0,individual=0,covered=0,activeActual=0,maxExcess=0,maxTailExcess=0,maxShadowError=0,tail=0,pruning=0,peak=A.size,trace=[];for(let t=0;t<c.T;t++){const s=schedule15(C,c,t);let Q=null;if(L.active){const o=fastSymObservation(C,L,c.tailBudget/c.T);ok(coeffDist(A,o.M)<=o.E+1e-9,"fast pre radius");Q=fastSymStep(C,L,c,s);collective+=Q.o.collective;individual+=Q.o.individual;covered++;}const B=baselineStep15(C,A,c,s);if(Q){const e=coeffDist(B.M,Q.M),d=coeffDist(exactSymbolic(C,L),Q.M);maxExcess=Math.max(maxExcess,e-Q.afterE);maxTailExcess=Math.max(maxTailExcess,d-Q.tail);maxShadowError=Math.max(maxShadowError,Q.tail);ok(e<=Q.afterE+1e-9&&d<=Q.tail+1e-9&&B.cutoff>=Q.o.lo&&B.cutoff<=Q.o.hi&&B.generated>=Q.o.collective,"refined certificate");activeActual+=B.generated;trace.push({step:t,lower:Q.o.collective,actual:B.generated,tail:Q.tail,E:Q.afterE,error:e});}actual+=B.generated;A=B.M;tail+=B.tail;pruning+=B.prune;peak=Math.max(peak,B.peak);ok(A.size<=c.hard,"hard cap");}const q=candidateForecast(C,roots15(C,c),c),net=collective-L.work-q.modeledWork;return {p:C.p,n:C.n,seed:c.seed,kind:c.kind,family:c.family??null,T:c.T,D,covered,actual,activeActual,individual,collective,ledgerWork:L.work,maxShadowError,maxExcess,maxTailExcess,peak,tail,pruning,candidateError:q.error,candidateWork:q.modeledWork,net,admit:net>0&&q.error<=c.errorCap,trace};}

function refinedCampaign(){const rows=[];for(const c of configs16())for(const D of [...new Set([Math.min(c.n,12),Math.min(c.n,24)])])rows.push(refinedAudit(ctx(c.p,c.n),c,D));return {scope:"PHASE_AND_MASK_LOCALIZED_SYMBOLIC_LEDGER",primitive:tailAudit(),rows};}

export {tailRange,phaseTail,tailAudit,refinedCampaign};
