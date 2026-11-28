import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {frequencyAudit} from './frequency.mjs';
import {indexedAudit} from './indexed.mjs';
import {horizon09} from './horizon.mjs';
import {rescueAudit} from './rescue.mjs';
const load=name=>JSON.parse(readFileSync(new URL('./'+name+'.json',import.meta.url),'utf8'));
let checks=0;
function compare(a,b,path='root'){
 if(typeof a==='number'){assert(Number.isFinite(a)&&Number.isFinite(b),path);assert(Math.abs(a-b)<=1e-10+1e-9*Math.abs(b),path+': '+a+' vs '+b);checks++;}
 else if(a&&typeof a==='object'){assert(b&&typeof b==='object',path);assert.equal(Array.isArray(a),Array.isArray(b),path);assert.deepEqual(Object.keys(a).sort(),Object.keys(b).sort(),path);for(const k of Object.keys(a))compare(a[k],b[k],path+'.'+k);}
 else assert.equal(a,b,path);
}
compare(frequencyAudit(),load('FREQUENCY'),'FREQUENCY');
compare(indexedAudit(),load('INDEXED'),'INDEXED');
const mismatches=[];
function diff(a,b,path){
 if(typeof a==='number'&&typeof b==='number'){if(!Number.isFinite(a)||Math.abs(a-b)>1e-10+1e-9*Math.abs(b))mismatches.push({path,actual:a,archived:b});}
 else if(a&&b&&typeof a==='object'&&typeof b==='object'){for(const k of new Set([...Object.keys(a),...Object.keys(b)]))diff(a[k],b[k],path+'.'+k);}
 else if(a!==b)mismatches.push({path,actual:a,archived:b});
}
for(const [name,actual] of [['HORIZON',horizon09().receipt],['RESCUE',rescueAudit()]]){
 const expected=load(name);
 assert.equal(actual.rows.length,expected.rows.length,name);
 for(let i=0;i<actual.rows.length;i++){
  const a=actual.rows[i],b=expected.rows[i];
  for(const k of ['p','n','seed','family','T','K','hard','mode','group','completed','stop'])assert.equal(a[k],b[k],name+'.'+i+'.'+k);
  assert(a.atoms<=a.hard&&a.bound<=.1+1e-10&&a.completed<=a.T);
  assert(Math.abs(a.gram_norm-1)<=a.bound+1e-8);
  if(a.max_dense_excess!==null)assert(a.max_dense_excess<=1e-9);
  if(a.mode==='rescue')assert(a.completed===a.T&&a.rescue_failures===0);
 }
 diff(actual,expected,name);
 console.log(JSON.stringify({scope:name,actual:actual.rows.map(({p,n,seed,family,mode,completed,stop,atoms,peak,bound,orth_wins,rescues})=>({p,n,seed,family,mode,completed,stop,atoms,peak,bound,orth_wins,rescues}))}));
}
console.log(JSON.stringify({scope:'HAD_QFT09_REPLAY',strict_primitive_numeric_checks:checks,strict_long_receipt_match:mismatches.length===0,trajectory_completion_and_certificate_status:'PASS',mismatch_count:mismatches.length,mismatches}));
