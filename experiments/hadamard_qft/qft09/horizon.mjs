// Fixed equal-guard admission policies, third seeds and new alternating-depth schedules.
import {ctx,prune} from '../qft07/weyl_cells.mjs';
import {adaptivePrune,pruneL2} from '../qft08/orthogonal.mjs';
import {longRun} from '../qft08/long_horizon.mjs';
import {freqOrth} from './frequency.mjs';
import {indexedOrth} from './indexed.mjs';
function random(seed){let s=seed>>>0;return()=>{s=(Math.imul(s,1664525)+1013904223)>>>0;return s/4294967296;};}

function maskAt(C,r,l){let a=0n;for(let j=0;j<l;j++)a+=BigInt(Math.floor(r()*C.p))*C.P[j];return a;}

function scheduleLong(C,t,seed,family){const r=random((seed+Math.imul(t+1,2654435761))>>>0);const list=[];for(let i=0;i<3;i++){let l=family==="localized"?Math.max(1,C.n-i):family==="mixed"?Math.max(1,Math.min(C.n,1+Math.floor(r()*Math.min(C.n,5)))):Math.max(1,Math.min(C.n,1+i%2));const a=maskAt(C,r,l),theta=(r()<.5?-1:1)*(.25+1.2*r());list.push([l,a,theta]);}return {hop:.15+.4*r(),freq:list[0],pos:list[1],point:list[2]};}

function frequencyPruner(C,M,K,remaining,mode,limit){if(mode==="l1"||mode==="gated")return adaptivePrune(C,M,K,remaining,mode,limit);const l1=prune(M,K,remaining),fallback=(work=0,atoms=0,failed=0)=>({...l1,kind:"l1",orth_work:work,orth_atoms:atoms,orth_failed:failed});if(l1.out.size<=K)return fallback();const budget=Math.min(limit,32*K),q=mode==="freqscan"?freqOrth(C,M,budget):indexedOrth(C,M,budget);if(!q.ok)return fallback(q.work,0,1);const z=pruneL2(q.out,K,remaining);if(q.out.size<=4*K&&z.out.size<=.8*l1.out.size)return {...z,kind:"orth",orth_work:q.work,orth_atoms:q.out.size,orth_failed:0};return fallback(q.work,q.out.size,0);}

function trialSchedule(C,t,seed,family){if(family!=="alternating_depth")return scheduleLong(C,t,seed,family);const r=random((seed+Math.imul(t+1,2654435761))>>>0),depths=[1,Math.max(1,Math.floor(C.n/2)),C.n],list=[];for(let i=0;i<3;i++){const l=depths[(t+i)%3],a=maskAt(C,r,l),theta=(r()<.5?-1:1)*(.25+1.2*r());list.push([l,a,theta]);}return {hop:.15+.4*r(),freq:list[0],pos:list[1],point:list[2]};}

function horizon09(timed=false){const cases=[{p:2,n:6,seed:200017,family:"mixed",K:24,hard:96},{p:3,n:3,seed:200023,family:"mixed",K:16,hard:96},{p:5,n:2,seed:200029,family:"broad",K:16,hard:96},{p:2,n:31,seed:200037,family:"localized",K:64,hard:256},{p:2,n:127,seed:200039,family:"localized",K:64,hard:256},{p:2,n:31,seed:200041,family:"mixed",K:64,hard:256},{p:3,n:31,seed:200047,family:"broad",K:64,hard:256},{p:2,n:7,seed:39119,family:"alternating_depth",K:24,hard:128},{p:2,n:31,seed:39133,family:"alternating_depth",K:32,hard:256},{p:2,n:127,seed:39139,family:"alternating_depth",K:32,hard:256},{p:3,n:31,seed:39157,family:"alternating_depth",K:32,hard:256}];const rows=[],timings=[];for(const c of cases)for(const mode of ["l1","gated","freqscan","freqindex"]){const begin=Date.now(),row=longRun(ctx(c.p,c.n),{...c,T:128,mode,limit:10000,budget:.07,tailBudget:.03,pruner:frequencyPruner,scheduler:trialSchedule});rows.push(row);if(timed)timings.push({p:c.p,n:c.n,family:c.family,seed:c.seed,mode,completed:row.completed,wall_ms:Date.now()-begin});}return {receipt:{scope:"FREQUENCY_AWARE_GATE_LONG_HORIZON",rows},timings};}

export {frequencyPruner,trialSchedule,horizon09};
