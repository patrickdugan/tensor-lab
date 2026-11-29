import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {audits} from './weyl_cells.mjs';
import {comparePruning} from './gram_pruning.mjs';
import {lazyAudit} from './lazy_radial.mjs';
let checks=0;
function compare(a,b,path='root'){
 if(typeof a==='number'){assert(Number.isFinite(a)&&Number.isFinite(b),path);assert(Math.abs(a-b)<=1e-10+1e-9*Math.abs(b),path);checks++;}
 else if(a&&typeof a==='object'){assert(b&&typeof b==='object',path);assert.equal(Array.isArray(a),Array.isArray(b),path);assert.deepEqual(Object.keys(a).sort(),Object.keys(b).sort(),path);for(const k of Object.keys(a))compare(a[k],b[k],path+'.'+k);}
 else assert.equal(a,b,path);
}
for(const [name,run] of [['AUDIT',audits],['PRUNING',comparePruning],['LAZY_RADIAL',lazyAudit]]){
 const expected=JSON.parse(readFileSync(new URL('./'+name+'.json',import.meta.url),'utf8'));
 compare(run(),expected,name);
}
console.log(JSON.stringify({scope:'HAD_QFT07_REPLAY',numeric_checks:checks,status:'PASS'}));
