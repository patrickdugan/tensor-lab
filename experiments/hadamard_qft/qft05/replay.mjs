import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {execFileSync} from 'node:child_process';
import {runAudit} from './shell_audit.mjs';
import {runTrajectories} from './trajectory_audit.mjs';

const load = path => JSON.parse(readFileSync(new URL(path, import.meta.url), 'utf8'));
let numbers=0;
function compare(a,b,path='root') {
  if (typeof a==='number') {
    assert.equal(typeof b,'number',path);
    assert(Number.isFinite(a) && Number.isFinite(b),path);
    assert(Math.abs(a-b)<=1e-10+1e-9*Math.abs(b),path+': '+a+' vs '+b);
    numbers++;
  } else if (a && typeof a==='object') {
    assert(b && typeof b==='object',path);
    assert.equal(Array.isArray(a),Array.isArray(b),path);
    assert.deepEqual(Object.keys(a).sort(),Object.keys(b).sort(),path);
    for(const k of Object.keys(a)) compare(a[k],b[k],path+'.'+k);
  } else assert.equal(a,b,path);
}
function checkBlobs(record) {
  for(const x of record.sources) {
    const blob=execFileSync('git',['hash-object',x.path],{encoding:'utf8'}).trim();
    assert.equal(blob,x.blob,'calibration source '+x.path);
  }
}
compare(runAudit(),load('./AUDIT.json'));
const res=runTrajectories();
const compact={...res,trajectories:res.trajectories.map(({history,...r})=>({...r,dimensions:history.map(x=>x.dimension)}))};
compare(compact,load('./TRAJECTORIES.json'));
const calibration=load('./CALIBRATION.json');
checkBlobs(calibration);
compare(JSON.parse(execFileSync(process.execPath,['calibration_audit.mjs'],{encoding:'utf8',maxBuffer:4*1024*1024})),calibration);
console.log(JSON.stringify({scope:'OFFLINE_REPLAY',numeric_comparisons:numbers,receipts:3,calibration_blobs:3,status:'PASS'}));
