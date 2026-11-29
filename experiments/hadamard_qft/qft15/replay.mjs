import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {audit15} from './ledger.mjs';
import {candidateCampaign} from './candidate.mjs';
const load=name=>JSON.parse(readFileSync(new URL('./'+name+'.json',import.meta.url),'utf8'));
const actual=audit15(),expected=load('LEDGER');
assert.equal(actual.rows.length,24);assert.equal(actual.rows.length,expected.rows.length);
for(let i=0;i<actual.rows.length;i++){
 const a=actual.rows[i],b=expected.rows[i];
 for(const k of ['p','n','kind','family','seed','T','K','shadowCap','shadowMode','completed','covered'])assert.equal(a[k],b[k],'ledger '+i+' '+k);
 assert.equal(a.completed,a.T);assert(a.collective>=a.individual&&a.collective<=a.activeActual);
 assert(a.maxExcess<=1e-9&&a.tail<=.03+1e-9&&a.pruning<=.03+1e-9);
 if(a.maxDenseExcess!==null)assert(a.maxDenseExcess<=1e-9);
 assert.equal(a.trace.length,a.covered);
 assert(a.shadowPeak<=Math.max(a.shadowCap,2));
 for(const t of a.trace){
  assert(t.actual>=t.collective&&t.collective>=t.individual);
  assert(t.lo<=t.actualCutoff&&t.actualCutoff<=t.hi);
  assert(t.actualError<=t.afterE+1e-9);
 }
}
const cand=candidateCampaign(actual.rows),expectedCand=load('CANDIDATE');
assert.equal(cand.rows.length,12);
for(let i=0;i<cand.rows.length;i++){
 const a=cand.rows[i],b=expectedCand.rows[i];
 for(const k of ['p','n','kind','family','seed','T','shadowMode','accurate','admit'])assert.equal(a[k],b[k],'candidate '+i+' '+k);
 assert(a.maxGramExcess<=1e-7);
 if(a.maxDenseExcess!==null)assert(a.maxDenseExcess<=1e-9);
 assert.equal(a.generated,a.K*a.T);
 assert.equal(a.net,a.protectedGenerated-a.modeledWork-a.ledgerWork);
 assert.equal(a.admit,a.net>0&&a.stateError<=.03);
}
assert.equal(cand.rows.filter(x=>x.accurate).length,8);
assert.equal(cand.rows.filter(x=>x.admit).length,0);
assert.deepEqual(cand.occupation,expectedCand.occupation);
assert.equal(cand.occupation.cases,96);assert.equal(cand.occupation.subsets,6984);
const mismatches=[];let checks=0;
function diff(a,b,path){
 if(typeof a==='number'&&typeof b==='number'){
  assert(Number.isFinite(a)&&Number.isFinite(b),path);checks++;
  if(Math.abs(a-b)>1e-10+1e-9*Math.abs(b))mismatches.push({path,actual:a,archived:b});
 } else if(a&&b&&typeof a==='object'&&typeof b==='object'){
  for(const k of new Set([...Object.keys(a),...Object.keys(b)]))diff(a[k],b[k],path+'.'+k);
 } else if(a!==b)mismatches.push({path,actual:a,archived:b});
}
diff(actual,expected,'LEDGER');diff(cand,expectedCand,'CANDIDATE');
console.log(JSON.stringify({scope:'HAD_QFT15_REPLAY',trajectories:actual.rows.length,candidateRuns:cand.rows.length,accurate:8,admitted:0,subsetChecks:cand.occupation.subsets,numericComparisons:checks,certificateStatus:'PASS',strictReceiptMatch:mismatches.length===0,mismatchCount:mismatches.length,mismatches}));
