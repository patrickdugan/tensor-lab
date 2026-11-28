import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {audit10} from './coalesce.mjs';
import {run10} from './horizon.mjs';
const load=name=>JSON.parse(readFileSync(new URL('./'+name+'.json',import.meta.url),'utf8'));
let checks=0;
function compare(a,b,path='root'){
 if(typeof a==='number'){assert(Number.isFinite(a)&&Number.isFinite(b),path);assert(Math.abs(a-b)<=1e-10+1e-9*Math.abs(b),path+': '+a+' vs '+b);checks++;}
 else if(a&&typeof a==='object'){assert(b&&typeof b==='object',path);assert.equal(Array.isArray(a),Array.isArray(b),path);assert.deepEqual(Object.keys(a).sort(),Object.keys(b).sort(),path);for(const k of Object.keys(a))compare(a[k],b[k],path+'.'+k);}
 else assert.equal(a,b,path);
}
compare(audit10(),load('COALESCE'),'COALESCE');
const mismatches=[];
function diff(a,b,path){
 if(typeof a==='number'&&typeof b==='number'){if(!Number.isFinite(a)||Math.abs(a-b)>1e-10+1e-9*Math.abs(b))mismatches.push({path,actual:a,archived:b});}
 else if(a&&b&&typeof a==='object'&&typeof b==='object'){for(const k of new Set([...Object.keys(a),...Object.keys(b)]))diff(a[k],b[k],path+'.'+k);}
 else if(a!==b)mismatches.push({path,actual:a,archived:b});
}
const actual=run10().receipt,expected=load('HORIZON');
assert.equal(actual.rows.length,expected.rows.length);
for(let i=0;i<actual.rows.length;i++){
 const a=actual.rows[i],b=expected.rows[i];
 for(const k of ['p','n','seed','family','T','K','hard','mode','completed','stop'])assert.equal(a[k],b[k],'HORIZON.'+i+'.'+k);
 assert(a.atoms<=a.hard&&a.bound<=.1+1e-10&&a.completed<=a.T);
 assert(Math.abs(a.gram_norm-1)<=a.bound+1e-8);
 if(a.max_dense_excess!==null)assert(a.max_dense_excess<=1e-9);
 assert(a.sweep_bound<=a.pruning_bound+1e-10);
}
diff(actual,expected,'HORIZON');
console.log(JSON.stringify({scope:'HAD_QFT10_REPLAY',strict_primitive_numeric_checks:checks,strict_long_receipt_match:mismatches.length===0,trajectory_completion_and_certificate_status:'PASS',mismatch_count:mismatches.length,mismatches,actual:actual.rows.map(({p,n,seed,family,mode,completed,atoms,peak,bound,admitted,sweep_work})=>({p,n,seed,family,mode,completed,atoms,peak,bound,admitted,sweep_work}))}));
