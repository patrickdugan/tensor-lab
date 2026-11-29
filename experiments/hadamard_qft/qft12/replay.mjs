import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {primitive12,campaign12} from './direct.mjs';
import {ablate} from './ablation.mjs';
const load=name=>JSON.parse(readFileSync(new URL('./'+name+'.json',import.meta.url),'utf8'));
const prim=primitive12();
assert.deepEqual(prim,load('PRIMITIVE'));
const mismatches=[];let checks=0;
function diff(a,b,path){
 if(typeof a==='number'&&typeof b==='number'){
  assert(Number.isFinite(a)&&Number.isFinite(b),path);checks++;
  if(Math.abs(a-b)>1e-10+1e-9*Math.abs(b))mismatches.push({path,actual:a,archived:b});
 } else if(a&&b&&typeof a==='object'&&typeof b==='object'){
  for(const k of new Set([...Object.keys(a),...Object.keys(b)]))diff(a[k],b[k],path+'.'+k);
 } else if(a!==b)mismatches.push({path,actual:a,archived:b});
}
function check(name,actual){
 const expected=load(name);assert.equal(actual.rows.length,expected.rows.length);
 for(let i=0;i<actual.rows.length;i++){
  const a=actual.rows[i],b=expected.rows[i];
  for(const k of ['p','n','seed','family','T','H','K','hard','fragment','mode','group','completed','stop'])assert.equal(a[k],b[k],name+'.'+i+'.'+k);
  assert.equal(a.completed,a.T);assert(a.atoms<=a.hard&&a.bound<=.1+1e-10);
  assert(a.tail_bound<=.03+1e-10&&a.pruning_bound<=.07+1e-10);
  assert(Math.abs(a.gram_norm-1)<=a.bound+1e-8);
  if(a.max_dense_excess!==null)assert(a.max_dense_excess<=1e-9);
  if(a.mode==='direct'||a.mode==='fourier_only'){
   assert.equal(a.rollouts,0);assert(a.paid_work>=a.observation_work);
   assert.equal(a.observation_work,a.events.reduce((s,e)=>s+e.work,0));
   assert.equal(a.switches,a.events.filter(e=>e.kind!=='keep').length);
   for(const e of a.events){
    assert(e.t===4||e.t===0&&a.fragment&&a.mode==='direct');
    for(const x of [e.before,e.after].filter(Boolean)){
     assert.equal(x.generated,x.atoms+x.extra);
     assert.equal(x.score,6*x.atoms+x.generated);
    }
    if(e.kind!=='keep'){
     assert(e.after&&e.after.score<e.before.score&&e.estimated_savings>e.work);
     assert(e.after.atoms<=3*a.K&&e.after.atoms<=a.hard);
    }
   }
  }else assert.equal(a.paid_work,a.committed_work+a.planning_work);
 }
 diff(actual,expected,name);
}
const campaign=campaign12().receipt,ablation=ablate().receipt;
check('CAMPAIGN',campaign);check('ABLATION',ablation);
const aggregate=(rows,mode)=>rows.filter(r=>r.mode===mode).reduce((s,r)=>s+r.paid_work,0);
const transfer=campaign.rows.filter(r=>r.group==='transfer');
const before=aggregate(transfer,'incumbent'),after=aggregate(transfer,'direct');
assert.equal(transfer.length,39);
assert(after<=.7*before,'direct transfer regression');
const abefore=aggregate(ablation.rows,'incumbent'),aafter=aggregate(ablation.rows,'direct');
assert(aafter<=.75*abefore,'fragment ablation aggregate regression');
console.log(JSON.stringify({scope:'HAD_QFT12_REPLAY',primitive_cases:prim.cases,primitive_count_status:'PASS',numeric_comparisons:checks,strict_receipt_match:mismatches.length===0,trajectory_and_admission_status:'PASS',transfer:{before,after,reduction:1-after/before},ablation:{before:abefore,after:aafter,reduction:1-aafter/abefore},mismatch_count:mismatches.length,mismatches}));
