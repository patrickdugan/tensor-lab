import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {plannerAudit} from './planner.mjs';
import {earlyAudit} from './early.mjs';
const load=name=>JSON.parse(readFileSync(new URL('./'+name+'.json',import.meta.url),'utf8'));
const mismatches=[];
let numericChecks=0;
function diff(a,b,path){
 if(typeof a==='number'&&typeof b==='number'){
  assert(Number.isFinite(a)&&Number.isFinite(b),path);numericChecks++;
  if(Math.abs(a-b)>1e-10+1e-9*Math.abs(b))mismatches.push({path,actual:a,archived:b});
 } else if(a&&b&&typeof a==='object'&&typeof b==='object'){
  for(const k of new Set([...Object.keys(a),...Object.keys(b)]))diff(a[k],b[k],path+'.'+k);
 } else if(a!==b)mismatches.push({path,actual:a,archived:b});
}
function check(name,actual){
 const expected=load(name);
 assert.equal(actual.rows.length,expected.rows.length,name);
 for(let i=0;i<actual.rows.length;i++){
  const a=actual.rows[i],b=expected.rows[i];
  for(const k of ['p','n','seed','family','T','H','K','hard','fragment','mode','group','completed','stop'])assert.equal(a[k],b[k],name+'.'+i+'.'+k);
  assert(a.atoms<=a.hard&&a.bound<=.1+1e-10&&a.completed<=a.T);
  assert(a.tail_bound<=.03+1e-10&&a.pruning_bound<=.07+1e-10);
  assert(Math.abs(a.gram_norm-1)<=a.bound+1e-8);
  if(a.max_dense_excess!==null)assert(a.max_dense_excess<=1e-9);
  assert.equal(a.paid_work,a.committed_work+a.planning_work);
  assert(a.paid_generated>=a.committed_generated&&a.planning_work>=0);
  assert.equal(a.history.reduce((s,h)=>s+h.length,0),a.completed);
  assert.equal(a.history.reduce((s,h)=>s+h.paid,0),a.paid_work);
  assert.equal(a.history.reduce((s,h)=>s+h.committed,0),a.committed_work);
  assert.equal(Object.values(a.selection).reduce((s,n)=>s+n,0),a.blocks);
  assert.equal(a.blocks-a.selection.keep,a.switches);
  if(a.mode==='incumbent')assert(a.planning_work===0&&a.rollouts===0&&a.switches===0);
  if(a.mode==='early')assert(a.history.filter(h=>h.choice!=='keep').every(h=>h.start===4||h.start===0&&a.fragment));
 }
 diff(actual,expected,name);
}
const planner=plannerAudit().receipt,early=earlyAudit().receipt;
check('PLANNER',planner);check('EARLY',early);
const transfer=early.rows.filter(r=>r.group==='transfer'),base=transfer.filter(r=>r.mode==='incumbent'),challenger=transfer.filter(r=>r.mode==='early');
assert.equal(base.length,13);assert.equal(challenger.length,13);
assert(transfer.every(r=>r.completed===128));
const before=base.reduce((s,r)=>s+r.paid_work,0),after=challenger.reduce((s,r)=>s+r.paid_work,0);
const wins=base.filter((r,i)=>challenger[i].paid_work<r.paid_work).length;
assert(after<=.7*before&&wins>=8,'early event transfer regression');
console.log(JSON.stringify({scope:'HAD_QFT11_REPLAY',numeric_comparisons:numericChecks,strict_receipt_match:mismatches.length===0,trajectory_and_accounting_status:'PASS',transfer:{before,after,wins,reduction:1-after/before},mismatch_count:mismatches.length,mismatches}));
