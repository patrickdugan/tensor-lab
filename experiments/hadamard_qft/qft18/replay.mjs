import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {audit18} from './runner.mjs';
const a=audit18(),b=JSON.parse(readFileSync(new URL('./AUDIT.json',import.meta.url),'utf8'));
assert.equal(a.primitiveChecks,144);assert(a.maxCoeff<1e-9&&a.maxDense<1e-9);
assert.equal(a.rows.length,6);
for(let i=0;i<a.rows.length;i++){
 const r=a.rows[i],s=b.rows[i];assert.equal(r.id,s.id);
 assert.equal(r.hybrid.admitted,s.hybrid.admitted);
 assert(r.sweepDistance<=r.legacy.errorBound+r.sweep.errorBound+1e-7);
 assert(r.hybridDistance<=r.legacy.errorBound+r.hybrid.errorBound+1e-7);
 if(r.hybrid.admitted)assert(r.hybrid.net>0&&r.hybrid.errorBound<=.03&&r.hybrid.protectedGenerated<=r.legacy.generated);
 else assert(r.hybridDistance<1e-7);
}
console.log(JSON.stringify({scope:'HAD_QFT18_REPLAY',primitiveChecks:a.primitiveChecks,maxCoeff:a.maxCoeff,maxDense:a.maxDense,admissions:a.rows.filter(r=>r.hybrid.admitted).map(r=>r.id),status:'PASS'}));
