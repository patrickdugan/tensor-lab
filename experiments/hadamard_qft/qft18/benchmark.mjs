import assert from 'node:assert/strict';
import {spawnSync} from 'node:child_process';
import {performance} from 'node:perf_hooks';
import {readFileSync,writeFileSync} from 'node:fs';
import os from 'node:os';
import {fileURLToPath} from 'node:url';
import {cases18,audit18} from './runner.mjs';
const reps=Number(process.env.HAD_BENCH_REPS??5),batch=Number(process.env.HAD_BENCH_BATCH??3);
assert(Number.isInteger(reps)&&reps>=3&&reps<=15&&Number.isInteger(batch)&&batch>=1&&batch<=20);
assert.equal(process.platform,'linux','RSS units are Linux KiB');
const cases=cases18(),modes=['legacy','sweep','hybrid'],jobs=cases.flatMap(c=>modes.map(mode=>({id:c.id,mode})));
const worker=fileURLToPath(new URL('./worker.mjs',import.meta.url));
const frozen=JSON.parse(readFileSync(new URL('./AUDIT.json',import.meta.url),'utf8'));
const numerical=audit18();assert.equal(numerical.primitiveChecks,144);
for(const r of numerical.rows){
 const b=frozen.rows.find(x=>x.id===r.id);assert(b&&r.hybrid.admitted===b.hybrid.admitted);
 assert(r.sweepDistance<=r.legacy.errorBound+r.sweep.errorBound+1e-7);
 assert(r.hybridDistance<=r.legacy.errorBound+r.hybrid.errorBound+1e-7);
}
let state=180018;
function rnd(){state=(Math.imul(state,1664525)+1013904223)>>>0;return state/4294967296;}
function shuffle(a){a=[...a];for(let i=a.length-1;i>0;i--){const j=Math.floor(rnd()*(i+1));[a[i],a[j]]=[a[j],a[i]];}return a;}
function affinity(){try{return readFileSync('/proc/self/status','utf8').match(/^Cpus_allowed_list:\s*(.*)$/m)?.[1]??null;}catch{return null;}}
const host={platform:process.platform,arch:process.arch,node:process.version,cpu:os.cpus()[0]?.model,logical_cpus:os.cpus().length,available_parallelism:os.availableParallelism(),allowed_cpus:affinity(),total_mem_bytes:os.totalmem(),kernel:os.release(),runner:process.env.RUNNER_ENVIRONMENT??null,commit:process.env.GITHUB_SHA??null};
const samples=[],fingerprints=new Map();
for(let repeat=0;repeat<reps;repeat++){
 const order=shuffle(jobs);
 for(let index=0;index<order.length;index++){
  const {id,mode}=order[index],start=performance.now();
  const p=spawnSync(process.execPath,[worker,id,mode,String(batch)],{encoding:'utf8',timeout:120000,maxBuffer:1024*1024,env:{...process.env,OPENBLAS_NUM_THREADS:'1',OMP_NUM_THREADS:'1'}});
  const processWall=performance.now()-start;
  assert.equal(p.status,0,p.stderr||String(p.error));
  const q=JSON.parse(p.stdout),key=id+':'+mode,expected=numerical.rows.find(x=>x.id===id)[mode];
  assert.equal(q.id,id);assert.equal(q.mode,mode);assert.equal(q.batch,batch);
  assert.equal(q.receipt.admitted,expected.admitted);
  for(const k of ['generated','emitted','finalAtoms'])assert.equal(q.receipt[k],expected[k],key+':'+k);
  assert(Math.abs(q.receipt.errorBound-expected.errorBound)<1e-9);
  if(fingerprints.has(key))assert.equal(q.digest,fingerprints.get(key),key+' nondeterministic endpoint');
  else fingerprints.set(key,q.digest);
  samples.push({id,mode,repeat,index,wall_ms:q.wall_ms,cpu_ms:q.user_ms+q.system_ms,user_ms:q.user_ms,system_ms:q.system_ms,process_wall_ms:processWall,max_rss_kib:q.max_rss_kib});
 }
}
const median=a=>{a=[...a].sort((a,b)=>a-b);return a.length%2?a[(a.length-1)/2]:(a[a.length/2-1]+a[a.length/2])/2;};
const stats=a=>({median:median(a),min:Math.min(...a),max:Math.max(...a)});
const rows=cases.map(c=>{
 const num=numerical.rows.find(x=>x.id===c.id);
 const metrics={};
 for(const mode of modes){const s=samples.filter(x=>x.id===c.id&&x.mode===mode);metrics[mode]={wall_ms:stats(s.map(x=>x.wall_ms)),cpu_ms:stats(s.map(x=>x.cpu_ms)),process_wall_ms:stats(s.map(x=>x.process_wall_ms)),max_rss_kib:stats(s.map(x=>x.max_rss_kib)),receipt:num[mode],digest:fingerprints.get(c.id+':'+mode)};}
 return {id:c.id,p:c.p,n:c.n,T:c.T,group:c.group,admitted:num.hybrid.admitted,metrics,speedup_legacy_over_hybrid:metrics.legacy.wall_ms.median/metrics.hybrid.wall_ms.median,speedup_sweep_over_hybrid:metrics.sweep.wall_ms.median/metrics.hybrid.wall_ms.median,speedup_legacy_over_sweep:metrics.legacy.wall_ms.median/metrics.sweep.wall_ms.median,sweepDistance:num.sweepDistance,hybridDistance:num.hybridDistance};
});
const receipt={scope:'ISOLATED_PROCESS_CPU_RSS_BENCHMARK',host,reps,batch,samples,rows,notes:'Each sample is a fresh Node process running batch independent solves; timed region includes context/input construction, admission and fallback, excludes endpoint hash and parent process startup. No warmup, no affinity pinning, sequential randomized order. RSS is post-exec Linux VmHWM in KiB including runtime/imports.'};
if(process.argv[2])writeFileSync(process.argv[2],JSON.stringify(receipt,null,2)+'\n');
console.log('HAD_QFT18_BENCHMARK '+JSON.stringify(receipt));
