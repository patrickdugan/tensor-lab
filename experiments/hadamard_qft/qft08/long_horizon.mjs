// HAD-QFT-08: bounded long-horizon benchmark, CPU only.
import {ctx,initial,fft,phaseMask,dense,dft,distance,gramNorm} from '../qft07/weyl_cells.mjs';
import {lazyRadial} from '../qft07/lazy_radial.mjs';
import {adaptivePrune} from './orthogonal.mjs';
function ok(v,m="assertion"){if(!v)throw Error(m);}

function random(seed){let s=seed>>>0;return()=>{s=(Math.imul(s,1664525)+1013904223)>>>0;return s/4294967296;};}

function valuation(C,a){if(a===0n)return C.n;let v=0;const p=BigInt(C.p);while(a%p===0n){a/=p;v++;}return v;}

function mul(a,b,c,d){return [a*c-b*d,a*d+b*c];}

function denseMask(C,x,l,a,t){let z=x.slice(),m=Number(C.P[l]),r=Number(a),c=Math.cos(t),d=Math.sin(t);for(let j=r;j<x.length/2;j+=m){z[2*j]=c*x[2*j]-d*x[2*j+1];z[2*j+1]=d*x[2*j]+c*x[2*j+1];}return z;}

function maskAt(C,r,l){let a=0n;for(let j=0;j<l;j++)a+=BigInt(Math.floor(r()*C.p))*C.P[j];return a;}

function scheduleLong(C,t,seed,family){const r=random((seed+Math.imul(t+1,2654435761))>>>0);const list=[];for(let i=0;i<3;i++){let l=family==="localized"?Math.max(1,C.n-i):family==="mixed"?Math.max(1,Math.min(C.n,1+Math.floor(r()*Math.min(C.n,5)))):Math.max(1,Math.min(C.n,1+i%2));const a=maskAt(C,r,l),theta=(r()<.5?-1:1)*(.25+1.2*r());list.push([l,a,theta]);}return {hop:.15+.4*r(),freq:list[0],pos:list[1],point:list[2]};}

function longDense(C,x,s){let y=dft(x,1);for(let k=0;k<y.length/2;k++){const j=C.n-valuation(C,BigInt(k)),a=-s.hop*j,[u,v]=mul(y[2*k],y[2*k+1],Math.cos(a),Math.sin(a));y[2*k]=u;y[2*k+1]=v;}return denseMask(C,denseMask(C,dft(denseMask(C,y,...s.freq),-1),...s.pos),...s.point);}

function mass(M){let s=0;for(const a of M.values())s+=Math.hypot(a.re,a.im);return s;}

function longRun(C,{seed,family,T,K,hard,mode,limit,budget,tailBudget,pruner=adaptivePrune,scheduler=scheduleLong}){let M=initial(C),bound=0,tail=0,pruning=0,peak=2,peakMass=mass(M),work=0,generated=0,orthWins=0,orthFails=0,stop="complete",completed=0,maxErr=0,maxExcess=0,checkpoints=[],sumAtoms=0;let full=C.N<=128n?dense(C,M):null;for(let t=0;t<T;t++){const s=scheduler(C,t,seed,family),R=lazyRadial(C,fft(C,M,1),s.hop,tailBudget/T);let V=phaseMask(C,R.out,...s.freq);V=fft(C,V,-1);V=phaseMask(C,V,...s.pos);V=phaseMask(C,V,...s.point);generated+=R.generated;peak=Math.max(peak,R.out.size,V.size);peakMass=Math.max(peakMass,mass(V));const q=pruner(C,V,K,Math.max(0,Math.min(budget/T,budget-pruning)),mode,limit);work+=q.orth_work;orthWins+=q.kind==="orth";orthFails+=q.orth_failed;peak=Math.max(peak,q.orth_atoms);if(q.out.size>hard){stop="hard_dictionary_limit";break;}M=q.out;tail+=R.bound;pruning+=q.bound;bound=tail+pruning;completed++;sumAtoms+=M.size;if(full){full=longDense(C,full,s);const error=distance(full,dense(C,M));maxErr=Math.max(maxErr,error);maxExcess=Math.max(maxExcess,error-bound);ok(error<=bound+1e-9,"long-horizon certificate");}if(completed===1||completed%16===0||completed===T)checkpoints.push({step:completed,atoms:M.size,bound,coefficient_mass:mass(M)});}ok(bound<=budget+tailBudget+1e-10,"global budget");const norm=gramNorm(C,M);ok(Math.abs(norm-1)<=bound+1e-8,"norm check");return {p:C.p,n:C.n,seed,family,T,K,hard,mode,completed,stop,atoms:M.size,peak,mean_atoms:completed?sumAtoms/completed:0,peak_coefficient_mass:peakMass,final_coefficient_mass:mass(M),generated,orth_work:work,orth_wins:orthWins,orth_fallbacks:orthFails,tail_bound:tail,pruning_bound:pruning,bound,gram_norm:norm,max_dense_error:full?maxErr:null,max_dense_excess:full?maxExcess:null,checkpoints};}

function longAudit(timed=false){const rows=[],timings=[];const cases=[{p:2,n:6,seed:11,family:"mixed",T:128,K:24,hard:96},{p:3,n:3,seed:17,family:"mixed",T:128,K:16,hard:96},{p:5,n:2,seed:23,family:"broad",T:128,K:16,hard:96},{p:2,n:31,seed:29,family:"localized",T:128,K:64,hard:256},{p:2,n:127,seed:31,family:"localized",T:128,K:64,hard:256},{p:2,n:31,seed:37,family:"mixed",T:128,K:64,hard:256},{p:3,n:31,seed:41,family:"broad",T:128,K:64,hard:256}];for(const q of cases)for(const mode of ["l1","orth","hybrid"]){const t=Date.now();const row=longRun(ctx(q.p,q.n),{...q,mode,limit:10000,budget:.07,tailBudget:.03});rows.push(row);if(timed)timings.push({p:q.p,n:q.n,family:q.family,mode,completed:row.completed,wall_ms:Date.now()-t});}return {receipt:{scope:"LONG_HORIZON_ORTHOGONAL_COSSET_STRESS",rows},timings};}

export {longRun,longAudit};
