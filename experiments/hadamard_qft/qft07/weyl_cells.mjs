// HAD-QFT-07: normalized modulated coset dictionary, BigInt labels and binary64 amplitudes.
function ok(v,m="assertion"){if(!v)throw Error(m);}

function ctx(p,n){ok(Number.isInteger(p)&&p>=2&&Number.isInteger(n)&&n>=1&&n*Math.log2(p)<=1000,"domain");for(let k=2;k*k<=p;k++)ok(p%k!==0,"prime required");const P=[1n],w=[1];for(let i=1;i<=n;i++){P.push(P[i-1]*BigInt(p));w.push(w[i-1]/Math.sqrt(p));}return {p,n,P,w,N:P[n]};}

function mod(x,m){const r=x%m;return r<0n?r+m:r;}

function phase(x,m){const a=mod(x,m);if(!a)return [1,0];const q=Number(((a<<55n)+(m>>1n))/m)/2**55,t=2*Math.PI*q;return [Math.cos(t),Math.sin(t)];}

function mul(a,b,c,d){return [a*c-b*d,a*d+b*c];}

function atom(C,l,a,b,re=1,im=0){ok(Number.isInteger(l)&&l>=0&&l<=C.n&&typeof a==="bigint"&&a>=0n&&a<C.P[l]&&typeof b==="bigint"&&Number.isFinite(re)&&Number.isFinite(im),"atom");return {l,a,b:mod(b,C.P[C.n-l]),re,im};}

function key(A){return A.l+":"+A.a+":"+A.b;}

function add(M,A){const k=key(A),v=M.get(k);if(v){v.re+=A.re;v.im+=A.im;if(v.re===0&&v.im===0)M.delete(k);}else if(A.re!==0||A.im!==0)M.set(k,{...A});}

function scale(A,c,d){const [re,im]=mul(A.re,A.im,c,d);return {...A,re,im};}

function fftAtom(C,A,sign){ok(sign===1||sign===-1);const l=C.n-A.l,a=mod(-BigInt(sign)*A.b,C.P[l]),b=mod(BigInt(sign)*A.a,C.P[A.l]),[c,d]=phase(BigInt(sign)*A.a*a,C.N);return atom(C,l,a,b,...mul(A.re,A.im,c,d));}

function fft(C,M,sign){const out=new Map();for(const A of M.values())add(out,fftAtom(C,A,sign));return out;}

function project(C,A,l,a){ok(Number.isInteger(l)&&l>=0&&l<=C.n&&typeof a==="bigint"&&a>=0n&&a<C.P[l],"mask");const k=Math.min(l,A.l);if(mod(a-A.a,C.P[k])!==0n)return null;if(l<=A.l)return {...A};const shift=(a-A.a)/C.P[A.l],m=C.P[C.n-A.l],[c,d]=phase(A.b*shift,m),w=C.w[l-A.l];return atom(C,l,a,A.b,...mul(A.re,A.im,w*c,w*d));}

function phaseMask(C,M,l,a,t){ok(Number.isFinite(t),"angle");const out=new Map();for(const A of M.values()){const B=project(C,A,l,a);if(B&&l<=A.l){add(out,scale(A,Math.cos(t),Math.sin(t)));continue;}add(out,A);if(B)add(out,scale(B,-2*Math.sin(t/2)**2,Math.sin(t)));}return out;}

function valuation(C,a){if(a===0n)return C.n;let v=0;const p=BigInt(C.p);while(a%p===0n){a/=p;v++;}return v;}

function radial(C,M,t){ok(Number.isFinite(t),"angle");const g=Array.from({length:C.n+1},(_,j)=>[Math.cos(t*j),-Math.sin(t*j)]),out=new Map();let generated=0;for(const A of M.values()){if(A.a!==0n){const [c,d]=g[C.n-valuation(C,A.a)];add(out,scale(A,c,d));generated++;continue;}const [c,d]=g[C.n-A.l];add(out,scale(A,c,d));generated++;for(let l=A.l+1;l<=C.n;l++){const k=C.n-l,B=project(C,A,l,0n);add(out,scale(B,g[k][0]-g[k+1][0],g[k][1]-g[k+1][1]));generated++;}}return {out,generated};}

function overlap(C,A,B){const k=Math.min(A.l,B.l);if(mod(A.a-B.a,C.P[k])!==0n)return [0,0];const l=Math.max(A.l,B.l),a=A.l>=B.l?A.a:B.a,m=C.P[C.n-l];if(mod(B.b-A.b,m)!==0n)return [0,0];const z=A.l===l?0n:A.b*((a-A.a)/C.P[A.l]),v=B.l===l?0n:B.b*((a-B.a)/C.P[B.l]),[c,d]=phase(v*C.P[B.l]-z*C.P[A.l],C.N),w=C.w[Math.abs(A.l-B.l)];return [c*w,d*w];}

function gramNorm(C,M){let s=0;const a=[...M.values()];for(let i=0;i<a.length;i++){const A=a[i];s+=A.re*A.re+A.im*A.im;for(let j=0;j<i;j++){const B=a[j],[u,v]=overlap(C,A,B),[c,d]=mul(A.re,-A.im,B.re,B.im);s+=2*(c*u-d*v);}}return Math.sqrt(Math.max(0,s));}

function prune(M,K,remaining){ok(Number.isInteger(K)&&K>=1&&remaining>=0,"pruning");const a=[...M.values()].sort((x,y)=>Math.hypot(x.re,x.im)-Math.hypot(y.re,y.im)||key(x).localeCompare(key(y))),out=new Map(M);let bound=0,removed=0;for(const A of a){if(out.size<=K)break;const v=Math.hypot(A.re,A.im);if(bound+v>remaining)break;out.delete(key(A));bound+=v;removed++;}return {out,bound,removed};}

function initial(C){const M=new Map(),l=Math.max(1,C.n-2);add(M,atom(C,1,0n,mod(C.P[C.n-1]-1n,C.P[C.n-1]),.8,0));add(M,atom(C,l,1n,0n,0,.6));return M;}

function schedule(C,t){const l=Math.max(1,C.n-1),a=mod(1n+BigInt(t%C.p)*C.P[Math.max(0,l-1)],C.P[l]);const m=Math.max(1,C.n-2),b=mod(1n+BigInt(t%C.p)*C.P[Math.max(0,m-1)],C.P[m]);return {hop:.19+.013*t,pos:[l,a,.45+.07*t],freq:[m,b,-.52+.03*t],point:[C.n,mod(1n+BigInt(t%C.p)*C.P[C.n-1],C.N),.31]};}

function step(C,M,t){const s=schedule(C,t),R=radial(C,fft(C,M,1),s.hop);let V=phaseMask(C,R.out,...s.freq);V=fft(C,V,-1);V=phaseMask(C,V,...s.pos);V=phaseMask(C,V,...s.point);return {out:V,generated:R.generated};}

function evolve(C,T,K,budget){let M=initial(C),bound=0,removed=0,peak=M.size,generated=0,history=[];for(let t=0;t<T;t++){const s=step(C,M,t);peak=Math.max(peak,s.out.size);generated+=s.generated;const q=prune(s.out,K,Math.max(0,budget-bound));bound+=q.bound;removed+=q.removed;M=q.out;history.push({step:t,atoms:M.size,bound,pruned:q.removed});}return {M,bound,removed,peak,generated,history};}

function denseAtom(C,A){ok(C.N<=1024n,"dense size");const N=Number(C.N),z=new Float64Array(2*N),m=C.P[C.n-A.l],w=C.w[C.n-A.l];for(let t=0n;t<m;t++){const x=Number(A.a+C.P[A.l]*t),[c,d]=phase(A.b*t,m),[r,i]=mul(A.re,A.im,c*w,d*w);z[2*x]=r;z[2*x+1]=i;}return z;}

function dense(C,M){const z=new Float64Array(2*Number(C.N));for(const A of M.values()){const y=denseAtom(C,A);for(let i=0;i<z.length;i++)z[i]+=y[i];}return z;}

function dft(x,s){const N=x.length/2,y=new Float64Array(x.length),w=1/Math.sqrt(N);for(let k=0;k<N;k++)for(let j=0;j<N;j++){const t=s*2*Math.PI*((j*k)%N)/N,c=Math.cos(t)*w,d=Math.sin(t)*w;y[2*k]+=c*x[2*j]-d*x[2*j+1];y[2*k+1]+=d*x[2*j]+c*x[2*j+1];}return y;}

function denseMask(C,x,l,a,t){let z=x.slice(),m=Number(C.P[l]),r=Number(a),c=Math.cos(t),d=Math.sin(t);for(let j=r;j<x.length/2;j+=m){z[2*j]=c*x[2*j]-d*x[2*j+1];z[2*j+1]=d*x[2*j]+c*x[2*j+1];}return z;}

function denseStep(C,x,t){const s=schedule(C,t);let y=dft(x,1);for(let k=0;k<y.length/2;k++){const j=C.n-valuation(C,BigInt(k)),a=-s.hop*j,[r,i]=mul(y[2*k],y[2*k+1],Math.cos(a),Math.sin(a));y[2*k]=r;y[2*k+1]=i;}y=denseMask(C,y,...s.freq);y=dft(y,-1);return denseMask(C,denseMask(C,y,...s.pos),...s.point);}

function distance(x,y){ok(x.length===y.length);let s=0;for(let j=0;j<x.length;j++)s+=(x[j]-y[j])**2;return Math.sqrt(s);}

function random(seed){let s=seed>>>0;return()=>{s=(Math.imul(s,1664525)+1013904223)>>>0;return s/4294967296;};}

function audits(){let fftErr=0,projErr=0,gramErr=0,checks=0,overlaps=0,small=[],large=[];for(const [p,n] of [[2,5],[2,7],[3,3],[5,2]]){const C=ctx(p,n),r=random(p*100+n),atoms=[];for(let j=0;j<40;j++){const l=Math.floor(r()*(n+1)),a=BigInt(Math.floor(r()*Number(C.P[l]))),b=BigInt(Math.floor(r()*Number(C.P[n-l]))),A=atom(C,l,a,b);atoms.push(A);for(const sign of [-1,1]){const got=denseAtom(C,fftAtom(C,A,sign)),want=dft(denseAtom(C,A),sign);fftErr=Math.max(fftErr,distance(got,want));checks++;}const k=Math.floor(r()*(n+1)),q=BigInt(Math.floor(r()*Number(C.P[k]))),B=project(C,A,k,q),got=B?denseAtom(C,B):new Float64Array(2*Number(C.N)),want=denseAtom(C,A);for(let x=0;x<want.length/2;x++)if(BigInt(x)%C.P[k]!==q){want[2*x]=0;want[2*x+1]=0;}projErr=Math.max(projErr,distance(got,want));checks++;}for(const A of atoms)for(const B of atoms){const x=denseAtom(C,A),y=denseAtom(C,B);let u=0,v=0;for(let j=0;j<x.length;j+=2){u+=x[j]*y[j]+x[j+1]*y[j+1];v+=x[j]*y[j+1]-x[j+1]*y[j];}const [c,d]=overlap(C,A,B);gramErr=Math.max(gramErr,Math.hypot(u-c,v-d));overlaps++;}let x=dense(C,initial(C));for(let t=0;t<6;t++)x=denseStep(C,x,t);const exact=evolve(C,6,100000,0),err=distance(x,dense(C,exact.M));ok(err<1e-10,"exact trajectory");for(const K of [8,16,32]){const a=evolve(C,6,K,.05),e=distance(x,dense(C,a.M)),gn=gramNorm(C,a.M),dn=distance(dense(C,a.M),new Float64Array(x.length));ok(e<=a.bound+1e-10&&a.bound<=.05+1e-12&&Math.abs(gn-dn)<1e-10,"pruned trajectory");small.push({p,n,N:Number(C.N),target_atoms:K,exact_atoms:exact.M.size,exact_peak:exact.peak,exact_error:err,atoms:a.M.size,peak:a.peak,pruned:a.removed,certificate:a.bound,error:e,gram_norm_error:Math.abs(gn-dn),history:a.history});}}ok(Math.max(fftErr,projErr,gramErr)<1e-10,"primitive audit");for(const [p,n] of [[2,31],[2,127],[2,511],[3,127],[5,127]]){const C=ctx(p,n);for(const K of [64,256]){const a=evolve(C,4,K,.025),norm=gramNorm(C,a.M);ok(Math.abs(norm-1)<=a.bound+1e-9,"large norm diagnostic");large.push({p,n,ambient_log10:n*Math.log10(p),target_atoms:K,atoms:a.M.size,peak:a.peak,generated:a.generated,pruned:a.removed,certificate:a.bound,gram_norm:norm,history:a.history});}}return {scope:"WEYL_COSET_DICTIONARY_SPARSE_TWO_DOMAIN_EVOLUTION",primitive_checks:checks,overlap_checks:overlaps,max_fft_error:fftErr,max_projection_error:projErr,max_overlap_error:gramErr,small,large};}

export {ctx,atom,add,fftAtom,fft,project,phaseMask,radial,overlap,gramNorm,prune,initial,schedule,step,evolve,denseAtom,dense,dft,denseStep,distance,audits};
