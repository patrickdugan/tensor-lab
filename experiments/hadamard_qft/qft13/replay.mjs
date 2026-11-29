import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {audit13} from './restricted.mjs';
import {fastAudit} from './phase_count.mjs';
const load=(path)=>JSON.parse(readFileSync(new URL(path,import.meta.url),'utf8'));
const expected=load('./RESTRICTED.json'),prior=load('../qft12/CAMPAIGN.json');
const configs=prior.rows.filter(r=>r.mode==='incumbent').map(({p,n,T,seed,family,group})=>({p,n,T,seed,family,group}));
const actual=audit13(),fast=fastAudit(actual,configs),expectedFast=load('./PHASE_COUNT.json');
assert.equal(actual.rows.length,16);assert.deepEqual(actual.controls,expected.controls);
for(let i=0;i<actual.rows.length;i++){
 const a=actual.rows[i],b=expected.rows[i];
 for(const k of ['p','n','l','b','T','q','kind','tailBudget','switchCap'])assert.equal(a[k],b[k],k);
 for(const k of ['R','rmax','d','K','projectionWork','first','lower','candidateGenerated','net','checked','phase_update_visits','net_after_prefix_checks','admit','min_phase_residue'])assert.equal(a.certificate[k],b.certificate[k],k);
 assert.equal(a.candGen,a.certificate.K*a.T);assert(a.actualSavings>=a.certificate.net);
 assert(a.baseTail<=a.tailBudget+1e-9&&a.candTail===0);
 if(a.maxExcess!==null)assert(a.maxExcess<=1e-9);
}
assert.equal(fast.wrap.length,24);assert.equal(fast.rejected,2);
assert.deepEqual(fast.replay,expectedFast.replay);
assert.deepEqual(fast.coverage,expectedFast.coverage);
assert.equal(fast.coverage.reduce((s,r)=>s+r.eligible,0),0);
assert.equal(fast.coverage.reduce((s,r)=>s+r.T,0),3968);
for(let i=0;i<fast.wrap.length;i++){
 const a=fast.wrap[i],b=expectedFast.wrap[i];
 for(const k of ['p','n','l','q','seed','R','rmax','d','K','projectionWork','lower','candidateGenerated','net','maskEvents','updates','observation','netAfterObservation','admit'])assert.equal(a[k],b[k],k);
 assert.equal(a.candGen,a.candidateGenerated);assert(a.actualSavings>=a.net);
 if(a.maxExcess!==null)assert(a.maxExcess<=1e-9);
}
const mismatches=[];let checks=0;
function diff(a,b,path){
 if(typeof a==='number'&&typeof b==='number'){
  assert(Number.isFinite(a)&&Number.isFinite(b),path);checks++;
  if(Math.abs(a-b)>1e-10+1e-9*Math.abs(b))mismatches.push({path,actual:a,archived:b});
 }else if(a&&b&&typeof a==='object'&&typeof b==='object'){
  for(const k of new Set([...Object.keys(a),...Object.keys(b)]))diff(a[k],b[k],path+'.'+k);
 }else if(a!==b)mismatches.push({path,actual:a,archived:b});
}
diff(actual,expected,'RESTRICTED');diff(fast,expectedFast,'PHASE_COUNT');
console.log(JSON.stringify({scope:'HAD_QFT13_REPLAY',restricted:actual.rows.length,signedWrap:fast.wrap.length,originalAdmitted:fast.replay.filter(x=>x.admit).length,wrapAdmitted:fast.wrap.filter(x=>x.admit).length,priorEligibleSteps:0,priorSteps:3968,numericComparisons:checks,certificateStatus:'PASS',strictReceiptMatch:mismatches.length===0,mismatchCount:mismatches.length,mismatches}));
