// HAD-QFT-07: absolute Gram majorant pruning with explicit overlap checks.
import {ctx,atom,add,fft,phaseMask,radial,overlap,prune,initial,step,dense,dft,denseStep,distance} from './weyl_cells.mjs';
function ok(v,m="assertion"){if(!v)throw Error(m);}

function mod(x,m){const r=x%m;return r<0n?r+m:r;}

function mul(a,b,c,d){return [a*c-b*d,a*d+b*c];}

function key(A){return A.l+":"+A.a+":"+A.b;}

function valuation(C,a){if(a===0n)return C.n;let v=0;const p=BigInt(C.p);while(a%p===0n){a/=p;v++;}return v;}

function denseMask(C,x,l,a,t){let z=x.slice(),m=Number(C.P[l]),r=Number(a),c=Math.cos(t),d=Math.sin(t);for(let j=r;j<x.length/2;j+=m){z[2*j]=c*x[2*j]-d*x[2*j+1];z[2*j+1]=d*x[2*j]+c*x[2*j+1];}return z;}

function random(seed){let s=seed>>>0;return()=>{s=(Math.imul(s,1664525)+1013904223)>>>0;return s/4294967296;};}

function pruneGram(C,M,K,remaining){ok(Number.isInteger(K)&&K>=1&&remaining>=0,"pruning");const a=[...M.values()].sort((x,y)=>Math.hypot(x.re,x.im)-Math.hypot(y.re,y.im)||key(x).localeCompare(key(y))),out=new Map(M),taken=[];let bound=0,pairs=0,nonzero=0;for(const A of a){if(out.size<=K)break;const v=Math.hypot(A.re,A.im);let cross=0;for(const {B,w} of taken){const [u,z]=overlap(C,A,B);const m=Math.hypot(u,z);cross+=w*m;pairs++;if(m)nonzero++;}const candidate=Math.hypot(bound,v,Math.sqrt(2)*Math.sqrt(v)*Math.sqrt(cross));if(candidate>remaining)break;bound=candidate;out.delete(key(A));taken.push({B:A,w:v});}return {out,bound,removed:taken.length,pairs,nonzero};}

function evolveMode(C,T,K,budget,mode,stepper=step,init=initial){let M=init(C),bound=0,removed=0,peak=M.size,generated=0,pairs=0,nonzero=0,history=[];for(let t=0;t<T;t++){const s=stepper(C,M,t);peak=Math.max(peak,s.out.size);generated+=s.generated;const q=mode==="gram"?pruneGram(C,s.out,K,Math.max(0,budget-bound)):prune(s.out,K,Math.max(0,budget-bound));bound+=q.bound;removed+=q.removed;pairs+=q.pairs??0;nonzero+=q.nonzero??0;M=q.out;history.push({step:t,atoms:M.size,bound,pruned:q.removed});}return {M,bound,removed,peak,generated,pairs,nonzero,history};}

function richInit(C){const M=new Map();add(M,atom(C,0,0n,0n,1,0));return M;}

function richSchedule(C,t){let r=random(9719+t*107+C.n*17+C.p),arr=[];for(let i=0;i<3;i++){const l=Math.max(1,Math.min(C.n,Math.floor(C.n/2)+(i%2))),m=C.P[l];let a=0n;for(let j=0;j<l;j++)a+=BigInt(Math.floor(r()*C.p))*C.P[j];arr.push([l,mod(a,m),.6+1.7*r()]);}return {hop:.23+.031*t,pos:arr[0],freq:arr[1],point:arr[2]};}

function richStep(C,M,t){const s=richSchedule(C,t),R=radial(C,fft(C,M,1),s.hop);let V=phaseMask(C,R.out,...s.freq);V=fft(C,V,-1);V=phaseMask(C,V,...s.pos);V=phaseMask(C,V,...s.point);return {out:V,generated:R.generated};}

function richDense(C,x,t){const s=richSchedule(C,t);let y=dft(x,1);for(let k=0;k<y.length/2;k++){const j=C.n-valuation(C,BigInt(k)),a=-s.hop*j,[r,i]=mul(y[2*k],y[2*k+1],Math.cos(a),Math.sin(a));y[2*k]=r;y[2*k+1]=i;}y=denseMask(C,y,...s.freq);y=dft(y,-1);return denseMask(C,denseMask(C,y,...s.pos),...s.point);}

function comparePruning(){const rows=[],stress=[],large=[];for(const [p,n] of [[2,5],[2,7],[3,3],[5,2]]){const C=ctx(p,n);for(const [name,stepper,init,denseStepper,T] of [["localized",step,initial,denseStep,6],["alternating_masks",richStep,richInit,richDense,8]]){let x=dense(C,init(C));for(let t=0;t<T;t++)x=denseStepper(C,x,t);const exact=evolveMode(C,T,100000,0,"l1",stepper,init),exactErr=distance(x,dense(C,exact.M));ok(exactErr<1e-10,"exact stress");for(const K of [4,8,16])for(const budget of [.025,.1])for(const mode of ["l1","gram"]){const a=evolveMode(C,T,K,budget,mode,stepper,init),error=distance(x,dense(C,a.M));ok(error<=a.bound+1e-10&&a.bound<=budget+1e-12,"pruning bound");rows.push({p,n,name,T,K,budget,mode,exact_atoms:exact.M.size,exact_error:exactErr,atoms:a.M.size,peak:a.peak,pruned:a.removed,certificate:a.bound,error,pairs:a.pairs,nonzero:a.nonzero,attained:a.M.size<=K});}}}
for(const [p,n] of [[2,127],[2,511],[3,127]]){const C=ctx(p,n);for(const mode of ["l1","gram"]){const a=evolveMode(C,4,64,.025,mode);large.push({p,n,mode,K:64,atoms:a.M.size,peak:a.peak,pruned:a.removed,certificate:a.bound,generated:a.generated,pairs:a.pairs,nonzero:a.nonzero});}}
const at=(name)=>{const a=rows.filter(r=>r.name===name),res={};for(const mode of ["l1","gram"]){const b=a.filter(r=>r.mode===mode);res[mode]={runs:b.length,attained:b.filter(r=>r.attained).length,mean_atoms:b.reduce((s,r)=>s+r.atoms,0)/b.length,mean_certificate:b.reduce((s,r)=>s+r.certificate,0)/b.length,mean_error:b.reduce((s,r)=>s+r.error,0)/b.length,max_error:Math.max(...b.map(r=>r.error))};}return res;};
return {scope:"ORTHOGONALITY_AWARE_PRUNING",rows,large,summary:{localized:at("localized"),alternating_masks:at("alternating_masks")}};}

export {pruneGram,comparePruning};
