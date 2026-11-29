// Independent support-geometry controls and necessary-condition audit of prior schedules.
import {ctx,atom,fftAtom,project} from '../qft07/weyl_cells.mjs';
import {posGeometry} from './perturb.mjs';
function ok(v,m="assertion"){if(!v)throw Error(m);}

function random(seed){let s=seed>>>0;return()=>{s=(Math.imul(s,1664525)+1013904223)>>>0;return s/4294967296;};}

function maskAt(C,r,l){let a=0n;for(let j=0;j<l;j++)a+=BigInt(Math.floor(r()*C.p))*C.P[j];return a;}

function scheduleLong(C,t,seed,family){const r=random((seed+Math.imul(t+1,2654435761))>>>0);const list=[];for(let i=0;i<3;i++){let l=family==="localized"?Math.max(1,C.n-i):family==="mixed"?Math.max(1,Math.min(C.n,1+Math.floor(r()*Math.min(C.n,5)))):Math.max(1,Math.min(C.n,1+i%2));const a=maskAt(C,r,l),theta=(r()<.5?-1:1)*(.25+1.2*r());list.push([l,a,theta]);}return {hop:.15+.4*r(),freq:list[0],pos:list[1],point:list[2]};}

function scheduler11(C,t,seed,family){if(family!=="alternating_depth")return scheduleLong(C,t,seed,family);const r=random((seed+Math.imul(t+1,2654435761))>>>0),depths=[1,Math.max(1,Math.floor(C.n/2)),C.n],list=[];for(let i=0;i<3;i++){const l=depths[(t+i)%3],a=maskAt(C,r,l),theta=(r()<.5?-1:1)*(.25+1.2*r());list.push([l,a,theta]);}return {hop:.15+.4*r(),freq:list[0],pos:list[1],point:list[2]};}

function geometryAudit14(){let checks=0,nonzero=0,disjoint=0,maxExcess=0,maxExactError=0;for(const [p,n] of [[2,5],[3,3],[5,2]]){const C=ctx(p,n);for(let l=0;l<n;l++){const m=n-l;for(let b=0n;b<C.P[m];b++){const c={l,b};for(let h=0;h<=n;h++)for(let a=0n;a<C.P[h];a++){const g=posGeometry(C,c,h,a);for(let r=0;r<=m;r++){const A=atom(C,l+r,0n,b),P=fftAtom(C,A,-1),z=project(C,P,h,a);const norm=z?Math.hypot(z.re,z.im):0;const expected=r<g.r0?0:C.w[Math.max(0,h-m+r)];ok(Math.abs(norm-expected)<1e-12,"support formula");ok(norm<=g.atten+1e-12,"attenuation envelope");maxExcess=Math.max(maxExcess,norm-g.atten);maxExactError=Math.max(maxExactError,Math.abs(norm-expected));checks++;nonzero+=norm>0;disjoint+=norm===0;}}}}}return {scope:"EXHAUSTIVE_SMALL_COSET_DEFECT_GEOMETRY",checks,nonzero,disjoint,maxExcess,maxExactError};}

function priorCoverage14(configs){let steps=0,nonzeroFreq=0,zeroFreq=0,positionDefect=0;for(const c of configs){const C=ctx(c.p,c.n);for(let t=0;t<c.T;t++){const s=scheduler11(C,t,c.seed,c.family);steps++;if(s.freq[1]===0n)zeroFreq++;else nonzeroFreq++;if(s.pos[0]>0&&s.pos[2]!==0||s.point[0]>0&&s.point[2]!==0)positionDefect++;}}return {scope:"PRIOR_SCHEDULE_NECESSARY_CONDITION_ONLY",configurations:configs.length,steps,nonzeroFreq,zeroFreq,positionDefect,fullWorkloadsCertified:0,reason:"prior campaigns include pruning/repartitioning and nonsingle-root initial states; integer-angle nested-frequency premise is not guaranteed"};}

export {geometryAudit14,priorCoverage14};
