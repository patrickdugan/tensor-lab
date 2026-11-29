import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {primitive16,campaign16} from './symbolic.mjs';
import {refinedCampaign} from './tail.mjs';
const load=name=>JSON.parse(readFileSync(new URL('./'+name+'.json',import.meta.url),'utf8'));
const primitive=primitive16(),coarse=campaign16(),refined=refinedCampaign();
assert.equal(primitive.cases,60);
assert(primitive.maxError<1e-9&&primitive.maxTailExcess<1e-9);
assert.equal(refined.primitive.checks,6432);
assert(refined.primitive.maxExcess<1e-9);
const mismatches=[];let checks=0;
function diff(a,b,path){
 if(typeof a==='number'&&typeof b==='number'){
  assert(Number.isFinite(a)&&Number.isFinite(b),path);checks++;
  if(Math.abs(a-b)>1e-10+1e-9*Math.abs(b))mismatches.push({path,actual:a,archived:b});
 } else if(a&&b&&typeof a==='object'&&typeof b==='object'){
  for(const k of new Set([...Object.keys(a),...Object.keys(b)]))diff(a[k],b[k],path+'.'+k);
 } else if(a!==b)mismatches.push({path,actual:a,archived:b});
}
for(const [name,actual] of [['CAMPAIGN',coarse],['TAIL',refined]]){
 const expected=load(name);
 assert.equal(actual.rows.length,19);assert.equal(actual.rows.length,expected.rows.length);
 for(let i=0;i<actual.rows.length;i++){
  const a=actual.rows[i],b=expected.rows[i];
  for(const k of ['p','n','seed','kind','family','T','D','covered'])assert.equal(a[k],b[k],name+'.'+i+'.'+k);
  assert(a.maxExcess<=1e-9&&a.collective<=a.activeActual&&a.individual<=a.collective);
  assert(a.tail<=.03+1e-9&&a.pruning<=.03+1e-9);
  assert.equal(a.net,a.collective-a.ledgerWork-a.candidateWork);
  assert.equal(a.admit,false);
  assert.equal(a.trace.length,a.covered);
  for(const r of a.trace){
   if(name==='CAMPAIGN'){
    assert(r.actual>=r.collective&&r.collective>=r.individual);
    assert(r.lo<=r.cutoff&&r.cutoff<=r.hi);
    assert(r.error<=r.afterE+1e-9);
   }else assert(r.actual>=r.lower&&r.error<=r.E+1e-9);
  }
  if(name==='CAMPAIGN'){
   assert.equal(a.completed,a.T);assert(a.maxPrefixExcess<=1e-9);
   if(a.maxDenseExcess!==null)assert(a.maxDenseExcess<=1e-9);
  }else assert(a.maxTailExcess<=1e-9);
 }
 diff(actual,expected,name);
}
diff(primitive,load('PRIMITIVE'),'PRIMITIVE');
const focus=refined.rows.find(r=>r.p===2&&r.n===127&&r.kind==='phase'&&r.D===12);
assert(focus&&focus.covered===32&&focus.collective>=4900&&focus.ledgerWork<=10000);
console.log(JSON.stringify({scope:'HAD_QFT16_REPLAY',primitive:primitive.cases,reverseSupportChecks:refined.primitive.checks,trajectories:coarse.rows.length+refined.rows.length,admitted:0,focus:{lower:focus.collective,work:focus.ledgerWork,net:focus.net},numericComparisons:checks,certificateStatus:'PASS',strictReceiptMatch:mismatches.length===0,mismatchCount:mismatches.length,mismatches}));
