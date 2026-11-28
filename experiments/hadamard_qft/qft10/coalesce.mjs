// HAD-QFT-10: sibling Fourier rotation and certified local coalescence.
import {ctx,atom,add,project,fft,gramNorm,dense,distance} from '../qft07/weyl_cells.mjs';
function ok(v,m="assertion"){if(!v)throw Error(m);}

function key(A){return A.l+":"+A.a+":"+A.b;}

function mod(x,m){const r=x%m;return r<0n?r+m:r;}

function phase(x,m){const a=mod(x,m);if(!a)return [1,0];const q=Number(((a<<55n)+(m>>1n))/m)/2**55,t=2*Math.PI*q;return [Math.cos(t),Math.sin(t)];}

function mul(a,b,c,d){return [a*c-b*d,a*d+b*c];}

function random(seed){let s=seed>>>0;return()=>{s=(Math.imul(s,1664525)+1013904223)>>>0;return s/4294967296;};}

function groupKey(C,A){return (A.l-1)+":"+A.a%C.P[A.l-1]+":"+A.b;}

function siblingTransform(C,children,l,a,b){ok(l>=1&&children.length===C.p,"siblings");const m=C.P[C.n-l],den=m*BigInt(C.p),w=C.w[1],parents=[];for(let k=0;k<C.p;k++){let re=0,im=0;const freq=b+BigInt(k)*m;for(let t=0;t<C.p;t++){const z=children[t];if(!z)continue;const [c,d]=phase(-freq*BigInt(t),den),[u,v]=mul(z.re,z.im,c*w,d*w);re+=u;im+=v;}parents.push(atom(C,l-1,a,freq,re,im));}return parents;}

function residual(C,children,parents,l){let e=0;const den=C.P[C.n-l+1],w=C.w[1];for(let t=0;t<C.p;t++){let re=0,im=0;for(const A of parents){const [c,d]=phase(A.b*BigInt(t),den),[u,v]=mul(A.re,A.im,c*w,d*w);re+=u;im+=v;}const v=children[t];e=Math.hypot(e,re-(v?.re??0),im-(v?.im??0));}return e;}

function coalesce(C,M,cap,limit=100000,fullOnly=false){ok(Number.isFinite(cap)&&cap>=0&&Number.isInteger(limit)&&limit>0,"coalescence limits");const bins=Array.from({length:C.n+1},()=>new Map());for(const A of M.values())add(bins[A.l],A);let work=0,bound=0,groups=0,merges=0,removed=0,stopped=false;outer:for(let l=C.n;l>=1;l--){const cells=new Map();for(const A of bins[l].values()){if(work>=limit){stopped=true;break outer;}work++;const k=groupKey(C,A);if(!cells.has(k))cells.set(k,[]);cells.get(k).push(A);}for(const group of cells.values()){if(group.length<2||fullOnly&&group.length!==C.p)continue;const cost=C.p*C.p*(C.p+1)+C.p*3;if(work+cost>limit){stopped=true;break outer;}work+=cost;groups++;const a=group[0].a%C.P[l-1],b=group[0].b,children=Array(C.p).fill(null);for(const A of group)children[Number((A.a-a)/C.P[l-1])]=A;const parents=siblingTransform(C,children,l,a,b).sort((A,B)=>Math.hypot(B.re,B.im)-Math.hypot(A.re,A.im)||(A.b<B.b?-1:A.b>B.b?1:0));let chosen=null;for(let count=0;count<group.length;count++){const keep=parents.slice(0,count),err=residual(C,children,keep,l);if(err<=Math.max(0,cap-bound)){chosen={keep,err};break;}}if(!chosen)continue;for(const A of group)bins[l].delete(key(A));for(const A of chosen.keep)add(bins[l-1],A);bound+=chosen.err;merges++;removed+=group.length-chosen.keep.length;}}const out=new Map();for(const B of bins)for(const A of B.values())add(out,A);ok(out.size<=M.size&&bound<=cap+1e-14,"coalescence invariant");return {out,bound,work,groups,merges,removed,stopped};}

function dualSweep(C,M,cap,limit,fullOnly=false){const P=coalesce(C,M,cap,limit,fullOnly);if(P.work>=limit)return {...P,dual_merges:0};const F=coalesce(C,fft(C,P.out,1),Math.max(0,cap-P.bound),limit-P.work,fullOnly);return {out:F.merges?fft(C,F.out,-1):P.out,bound:P.bound+F.bound,work:P.work+F.work,groups:P.groups+F.groups,merges:P.merges+F.merges,removed:P.removed+F.removed,stopped:P.stopped||F.stopped,dual_merges:F.merges};}

function splitTo(C,M,levels){let X=new Map(M);for(let i=0;i<levels;i++){const Y=new Map();for(const A of X.values()){if(A.l===C.n){add(Y,A);continue;}for(let t=0;t<C.p;t++)add(Y,project(C,A,A.l+1,A.a+BigInt(t)*C.P[A.l]));}X=Y;}return X;}

function audit10(){let rows=[],randomRows=[],maxExcess=-Infinity;for(const [p,n] of [[2,6],[3,4],[5,3],[7,2],[2,127],[3,127],[5,127]]){const C=ctx(p,n);for(const kind of ["single","overlapping"]){const M=new Map();for(let j=0;j<(kind==="single"?1:4);j++){const l=Math.min(1+j%2,n-1),a=BigInt(j)%C.P[l],b=BigInt(1+3*j)%C.P[n-l];add(M,atom(C,l,a,b,.2+j*.1,-.17+j*.02));}for(const depth of [1,2,3]){const X=splitTo(C,M,depth),Z=coalesce(C,X,1e-10,1000000);const large=C.N>1024n,err=large?null:distance(dense(C,X),dense(C,Z.out));if(err!==null){maxExcess=Math.max(maxExcess,err-Z.bound);ok(err<=Z.bound+1e-10,"split inverse");}if(kind==="single")ok(Z.out.size===1,"single mode recovery");const nm=Math.abs(gramNorm(C,X)-gramNorm(C,Z.out));ok(nm<=Z.bound+1e-9,"norm");rows.push({p,n,kind,depth,initial:M.size,split:X.size,final:Z.out.size,merges:Z.merges,bound:Z.bound,error:err,norm_difference:nm,work:Z.work});}}}
for(const [p,n] of [[2,6],[3,4],[5,3]]){const C=ctx(p,n),r=random(19081+p);for(let t=0;t<24;t++){const M=new Map();const l=1+Math.floor(r()*(n-1)),a=BigInt(Math.floor(r()*Number(C.P[l]))),b=BigInt(Math.floor(r()*Number(C.P[n-l])));add(M,atom(C,l,a,b,.8,.6));const X=splitTo(C,M,1+Math.floor(r()*Math.min(2,n-l)));const input=new Map();for(const A of X.values()){if(t%3===0&&r()<.2)continue;add(input,{...A,re:A.re+(r()-.5)*.03,im:A.im+(r()-.5)*.03});}for(const cap of [0,1e-5,.01,.1]){const Z=coalesce(C,input,cap,1000000),e=distance(dense(C,input),dense(C,Z.out));ok(e<=Z.bound+1e-10,"approx merge");maxExcess=Math.max(maxExcess,e-Z.bound);randomRows.push({p,n,t,cap,input:input.size,output:Z.out.size,merges:Z.merges,error:e,bound:Z.bound,work:Z.work});}}}
const C=ctx(2,5),M=new Map();add(M,atom(C,1,0n,0n,.3,.1));add(M,atom(C,1,1n,0n,.1,-.2));const q=coalesce(C,M,0,10000);ok(q.out.size===2,"incompatible siblings wrongly merged");const stopped=coalesce(C,splitTo(C,M,2),1,1);ok(stopped.stopped&&stopped.merges===0,"cap");return {scope:"CERTIFIED_SIBLING_COALESCENCE",rows,randomRows,max_dense_excess:maxExcess,negative_controls:2};}

export {siblingTransform,residual,coalesce,dualSweep,splitTo,audit10};
