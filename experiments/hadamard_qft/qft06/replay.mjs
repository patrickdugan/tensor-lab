import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {execFileSync} from 'node:child_process';
import {audit} from './compact.mjs';
const expected=JSON.parse(readFileSync(new URL('./AUDIT.json',import.meta.url),'utf8'));
let checks=0;
function compare(a,b,path='root'){
 if(typeof a==='number'){assert(Number.isFinite(a)&&Number.isFinite(b),path);assert(Math.abs(a-b)<=1e-9+1e-9*Math.abs(b),path);checks++;}
 else if(a&&typeof a==='object'){assert(b&&typeof b==='object',path);assert.equal(Array.isArray(a),Array.isArray(b),path);assert.deepEqual(Object.keys(a).sort(),Object.keys(b).sort(),path);for(const k of Object.keys(a))compare(a[k],b[k],path+'.'+k);}
 else assert.equal(a,b,path);
}
compare(audit(),expected);
const result=JSON.parse(execFileSync(process.execPath,['benchmark.mjs'],{cwd:new URL('.',import.meta.url),encoding:'utf8',maxBuffer:4*1024*1024}));
assert.equal(result.rows.length,3);
for(const row of result.rows){assert(row.error_after_12<1e-10);assert(row.compact.median_ms>=0&&row.full.median_ms>=0);}
console.log(JSON.stringify({scope:'HAD_QFT06_REPLAY',checks,status:'PASS',benchmark:result},null,2));
