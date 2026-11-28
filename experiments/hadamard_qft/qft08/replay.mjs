import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {orthAudit} from './orthogonal.mjs';
import {longAudit} from './long_horizon.mjs';
import {gateAudit} from './gate_audit.mjs';
let checks=0;
function compare(a,b,path='root'){
 if(typeof a==='number'){assert(Number.isFinite(a)&&Number.isFinite(b),path);assert(Math.abs(a-b)<=1e-10+1e-9*Math.abs(b),path);checks++;}
 else if(a&&typeof a==='object'){assert(b&&typeof b==='object',path);assert.equal(Array.isArray(a),Array.isArray(b),path);assert.deepEqual(Object.keys(a).sort(),Object.keys(b).sort(),path);for(const k of Object.keys(a))compare(a[k],b[k],path+'.'+k);}
 else assert.equal(a,b,path);
}
for(const [name,run] of [['ORTHOGONAL',orthAudit],['LONG_HORIZON',()=>longAudit().receipt],['GATE',()=>gateAudit().receipt]]){
 const expected=JSON.parse(readFileSync(new URL('./'+name+'.json',import.meta.url),'utf8'));
 compare(run(),expected,name);
}
console.log(JSON.stringify({scope:'HAD_QFT08_REPLAY',numeric_checks:checks,status:'PASS'}));
