import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {runAudit17,campaign17} from './runs.mjs';
import {compiledAudit} from './compiled.mjs';
import {actualCandidateAudit17} from './execute.mjs';
const load=name=>JSON.parse(readFileSync(new URL('./'+name+'.json',import.meta.url),'utf8'));
const prim=runAudit17(),raw=campaign17(),comp=compiledAudit(),exec=actualCandidateAudit17();
assert.equal(prim.cases,96);assert.equal(prim.steps,576);assert.equal(prim.masks,4608);assert.equal(prim.dualChecks,20736);
assert(prim.maxMag<1e-9&&prim.maxMass<1e-9&&prim.maxMask<1e-9&&prim.maxDual<1e-8);
const mismatches=[];let checks=0;
function diff(a,b,path){
 if(typeof a==='number'&&typeof b==='number'){
  assert(Number.isFinite(a)&&Number.isFinite(b),path);checks++;
  if(Math.abs(a-b)>1e-10+1e-9*Math.abs(b))mismatches.push({path,actual:a,archived:b});
 }else if(a&&b&&typeof a==='object'&&typeof b==='object'){
  for(const k of new Set([...Object.keys(a),...Object.keys(b)]))diff(a[k],b[k],path+'.'+k);
 }else if(a!==b)mismatches.push({path,actual:a,archived:b});
}
for(const [name,obj,count] of [['CAMPAIGN',raw,24],['COMPILED',comp,20]]){
 const frozen=load(name);assert.equal(obj.rows.length,count);assert.equal(frozen.rows.length,count);
 for(let i=0;i<count;i++){
  const a=obj.rows[i],b=frozen.rows[i];
  for(const k of ['p','n','seed','kind','family','T','mode','group','rootCount','covered','admit'])assert.equal(a[k],b[k],name+'.'+i+'.'+k);
  assert(a.covered<=a.T&&a.collective>=a.individual&&a.collective<=a.activeActual);
  assert(a.maxMag<=1e-9&&a.maxExcess<=1e-9&&a.tail<=.03+1e-9&&a.pruning<=.03+1e-9);
  assert.equal(a.net,a.collective-a.ledgerWork-a.candidateWork);
  assert.equal(a.admit,a.net>0&&a.candidateError<=.03);
  assert.equal(a.trace.length,a.covered);
  for(const t of a.trace){
   assert(t.actual>=t.lower&&t.lower>=t.individual);
   assert(t.lo<=t.cutoff&&t.cutoff<=t.hi&&t.error<=t.E+1e-9);
  }
 }
 diff(obj,frozen,name);
}
assert.equal(raw.rows.filter(x=>x.admit).length,0);
const admitted=comp.rows.filter(x=>x.admit);
assert.equal(admitted.length,2);
assert(admitted.every(x=>x.group==='new_roots'&&x.mode==='compiled_runs'&&x.p===2&&x.covered===x.T&&x.net>0));
assert.deepEqual(admitted.map(x=>x.n),[255,511]);
const frozenExec=load('EXECUTE');assert.equal(exec.rows.length,6);
for(let i=0;i<exec.rows.length;i++){
 const a=exec.rows[i],b=frozenExec.rows[i];
 for(const k of ['p','n','seed','T','rootCount','candidateTerms','candidateGenerated','candidateWork'])assert.equal(a[k],b[k],k);
 assert.equal(a.candidateGenerated,a.candidateTerms*a.T);
 assert(a.gramDistance<=a.errorBound+a.baselineTail+a.baselinePruning+1e-7);
 if(a.denseError!==null)assert(a.denseError<=a.errorBound+1e-9);
 const z=admitted.find(x=>x.p===a.p&&x.n===a.n&&x.seed===a.seed);
 if(z){assert.equal(a.candidateWork,z.candidateWork);assert(Math.abs(a.errorBound-z.candidateError)<1e-9);}
}
diff(prim,load('PRIMITIVE'),'PRIMITIVE');diff(exec,frozenExec,'EXECUTE');
console.log(JSON.stringify({scope:'HAD_QFT17_REPLAY',primitiveCases:prim.cases,dualChecks:prim.dualChecks,forecastRuns:44,candidateRuns:6,admitted:admitted.map(({p,n,net,candidateError})=>({p,n,net,candidateError})),numericComparisons:checks,certificateStatus:'PASS',strictReceiptMatch:mismatches.length===0,mismatchCount:mismatches.length,mismatches}));
