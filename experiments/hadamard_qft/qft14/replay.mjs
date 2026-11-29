import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {audit14} from './perturb.mjs';
import {geometryAudit14,priorCoverage14} from './geometry.mjs';
const load=(path)=>JSON.parse(readFileSync(new URL(path,import.meta.url),'utf8'));
const prior=load('../qft12/CAMPAIGN.json'),configs=prior.rows.filter(r=>r.mode==='incumbent').map(({p,n,T,seed,family,group})=>({p,n,T,seed,family,group}));
const geometry={geometry:geometryAudit14(),coverage:priorCoverage14(configs)};
assert.deepEqual(geometry,load('./GEOMETRY.json'));
const actual=audit14(),expected=load('./PERTURB.json');
assert.equal(actual.rows.length,13);
for(let i=0;i<actual.rows.length;i++){
 const a=actual.rows[i],b=expected.rows[i];
 for(const k of ['p','n','l','b','T','kind','interval','strength','q','completed','stopped'])assert.equal(a[k],b[k],k);
 for(const k of ['R','rmax','d','K','projectionWork','lower','candidateGenerated','net','observation','netAfterObservation','admit','defects','disjoint','firstUncertified'])assert.equal(a.certificate[k],b.certificate[k],k);
 assert.equal(a.completed,a.T);assert.equal(a.candGen,a.certificate.candidateGenerated);
 assert.equal(a.candidateAtoms,a.certificate.K);assert(a.actualSavings>=a.certificate.net);
 assert(a.baseTail<=.03+1e-9&&a.maxCoeffExcess<=1e-9&&a.maxWeightedRatio<=1+1e-9);
 if(a.maxDenseExcess!==null)assert(a.maxDenseExcess<=1e-9);
 if(a.certificate.admit)assert(a.certificate.netAfterObservation>0&&a.certificate.candidateError<=.03&&a.certificate.disjoint===a.certificate.defects);
 for(const row of a.trace)assert(row.generated>=row.lower&&row.actualCoeffError<=row.coefficientBound+1e-9);
}
assert.equal(actual.rows.filter(r=>r.certificate.admit).length,6);
assert(actual.rows.filter(r=>r.commutator!==null).some(r=>r.commutator>1e-9));
const mismatches=[];let checks=0;
function diff(a,b,path){
 if(typeof a==='number'&&typeof b==='number'){
  assert(Number.isFinite(a)&&Number.isFinite(b),path);checks++;
  if(Math.abs(a-b)>1e-10+1e-9*Math.abs(b))mismatches.push({path,actual:a,archived:b});
 }else if(a&&b&&typeof a==='object'&&typeof b==='object'){
  for(const k of new Set([...Object.keys(a),...Object.keys(b)]))diff(a[k],b[k],path+'.'+k);
 }else if(a!==b)mismatches.push({path,actual:a,archived:b});
}
diff(actual,expected,'PERTURB');
console.log(JSON.stringify({scope:'HAD_QFT14_REPLAY',geometryChecks:geometry.geometry.checks,trajectories:actual.rows.length,admissions:6,priorCertified:geometry.coverage.fullWorkloadsCertified,numericComparisons:checks,certificateStatus:'PASS',strictReceiptMatch:mismatches.length===0,mismatchCount:mismatches.length,mismatches}));
