// HAD-QFT-05: dependency-free CPU audit, native ES module.
// Exact integer modular checks; all amplitudes/norm estimates binary64.
function check(ok,msg="audit assertion"){if(!ok)throw Error(msg);}

function prime(p){if(!Number.isSafeInteger(p)||p<2)return false;for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;}

function size(p,n){check(prime(p)&&Number.isInteger(n)&&n>=1,"prime and positive exponent required");const N=p**n;check(Number.isSafeInteger(N),"unsafe ambient dimension");return N;}

function orderLabel(x,p,n){if(x===0)return 0;let j=n;while(x%p===0){x/=p;j--;}return j;}

function weights(p,n){return Array.from({length:n+1},(_,j)=>j===0?1:(p-1)*p**(j-1));}

function maxdiff(a,b){check(a.length===b.length);let m=0;for(let i=0;i<a.length;i++)m=Math.max(m,Math.abs(a[i]-b[i]));return m;}

function qApply(p,n,x){check(x.length===n+1);const y=Float64Array.from(x).reverse(),c=Math.sqrt((p-1)/p),d=1/Math.sqrt(p);for(let j=n-1;j>=0;j--){const a=y[j],b=y[j+1];y[j]=c*a+d*b;y[j+1]=-d*a+c*b;}return y;}

function qEntry(p,n,i,j){if(i>0&&j>0&&i+j>n+1)return 0;const w=k=>k===0?1:(p-1)*p**(k-1);return Math.sqrt(w(i)*w(j)/p**n)*(i>0&&j>0&&i+j===n+1?-1/(p-1):1);}

function radialFilter(p,n,g,x){const y=qApply(p,n,x);for(let j=0;j<=n;j++)y[j]*=g[j];return qApply(p,n,y);}

function coefficients(g){return Array.from(g,(v,j)=>j+1<g.length?v-g[j+1]:v);}

function treeFilter(p,n,g,x){const N=size(p,n);check(x.length===N&&g.length===n+1);const levels=[Float64Array.from(x)];for(let j=n;j>0;j--){const prev=levels.at(-1),m=prev.length/p,next=new Float64Array(m);for(let i=0;i<prev.length;i++)next[i%m]+=prev[i];levels.push(next);}const a=coefficients(g);let y=new Float64Array([a[0]*levels[n][0]/N]);for(let j=1;j<=n;j++){const sums=levels[n-j],z=new Float64Array(sums.length),den=N/sums.length;for(let r=0;r<z.length;r++)z[r]=y[r%y.length]+a[j]*sums[r]/den;y=z;}return y;}

function scaledKernel(p,n,g,t){const a=coefficients(g);let s=0,m=1;for(let j=0;j<=n;j++){if(t%m===0)s+=a[j]*m;m*=p;}return s;}

function denseFilter(p,n,g,x){const N=size(p,n),k=Array.from({length:N},(_,t)=>scaledKernel(p,n,g,t)/N);return Float64Array.from({length:N},(_,i)=>{let s=0;for(let j=0;j<N;j++)s+=k[(i-j+N)%N]*x[j];return s;});}

function powmod(a,e,q){let r=1;while(e){if(e%2)r=r*a%q;a=a*a%q;e=Math.floor(e/2);}return r;}

function mod(a,q){return ((a%q)+q)%q;}

function exactNTT(p,n,g){const N=size(p,n);check(N<=1024&&g.every(Number.isSafeInteger));let q=N+1;while(!prime(q))q+=N;check(q*q<Number.MAX_SAFE_INTEGER);let z=0;for(let a=2;a<q;a++){const r=powmod(a,(q-1)/N,q);if(powmod(r,N,q)===1&&powmod(r,N/p,q)!==1){z=r;break;}}check(z!==0,"primitive root");const zs=Array.from({length:N},(_,k)=>powmod(z,k,q));const freq=Array.from({length:N},(_,k)=>g[orderLabel(k,p,n)]);let maxNumerator=0;for(let t=0;t<N;t++){let s=0;for(let k=0;k<N;k++)s=mod(s+freq[k]*zs[k*t%N],q);const v=scaledKernel(p,n,g,t);maxNumerator=Math.max(maxNumerator,Math.abs(v));check(s===mod(v,q),"NTT/tree disagreement");}return {q,root:z,checks:N,max_abs_numerator:maxNumerator};}

function embed(p,n,x){const w=weights(p,n);return Float64Array.from({length:p**n},(_,i)=>{const j=orderLabel(i,p,n);return x[j]/Math.sqrt(w[j]);});}

function compress(p,n,x){const w=weights(p,n),y=new Float64Array(n+1);for(let i=0;i<x.length;i++){const j=orderLabel(i,p,n);y[j]+=x[i]/Math.sqrt(w[j]);}return y;}

function norm(x){let s=0;for(const v of x)s+=v*v;return Math.sqrt(s);}

function phaseLeakage(p,n,v){const N=size(p,n),w=weights(p,n);check(v.length===N&&v.every(Number.isFinite));const re=new Float64Array(n+1),im=new Float64Array(n+1),mean=new Float64Array(n+1),variance=new Float64Array(n+1),leak=new Float64Array(n+1);for(let i=0;i<N;i++){const j=orderLabel(i,p,n);re[j]+=Math.cos(v[i])/w[j];im[j]+=Math.sin(v[i])/w[j];mean[j]+=v[i]/w[j];}for(let i=0;i<N;i++){const j=orderLabel(i,p,n);variance[j]+=(v[i]-mean[j])**2/w[j];leak[j]+=((Math.cos(v[i])-re[j])**2+(Math.sin(v[i])-im[j])**2)/w[j];}return {re,im,mean,variance,leak,operator_norm:Math.sqrt(Math.max(...leak)),generator_norm:Math.sqrt(Math.max(...variance))};}

function causalBound(p,n,g){const a=coefficients(g);return a.reduce((s,v,j)=>{const m=p**(n-j);return s+Math.abs(v)/(2*m*Math.sin(Math.PI/(4*m+2)));},0);}

function reverseDigits(x,p,n){let y=0;for(let j=0;j<n;j++){y=y*p+x%p;x=Math.floor(x/p);}return y;}

function causalProbe(p,n,g,reverse=false){const N=size(p,n),ord=Array.from({length:N},(_,i)=>reverse?reverseDigits(i,p,n):i);const A=Array.from({length:N},(_,i)=>Float64Array.from({length:N},(_,j)=>j<=i?scaledKernel(p,n,g,ord[i]-ord[j])/N:0));const mv=(x,tr)=>Float64Array.from({length:N},(_,i)=>{let z=0;for(let j=0;j<N;j++)z+=(tr?A[j][i]:A[i][j])*x[j];return z;});let lower=0;for(let s=0;s<3;s++){let x=Float64Array.from({length:N},(_,i)=>Math.sin((i+1)*(s+1)*.517)+.37);for(let it=0;it<400;it++){const y=mv(mv(x,false),true),r=norm(y);if(r===0)break;x=Float64Array.from(y,v=>v/r);}const r=norm(x);if(r)lower=Math.max(lower,norm(mv(Float64Array.from(x,v=>v/r),false)));}const bound=causalBound(p,n,g);check(lower<=bound+1e-10,"causal certificate");return {lower_estimate:lower,certified_analytic_upper:bound};}

function gray(x){return x^(x>>1);}

function mux(angles,controls,target){const k=controls.length;if(k===0)return [["ry",target,angles[0]]];const d=2**k,out=[];for(let i=0;i<d;i++){const g=gray(i);let a=0;for(let b=0;b<d;b++){let v=b&g,parity=0;while(v){parity^=1;v&=v-1;}a+=(parity?-1:1)*angles[b]/d;}out.push(["ry",target,a]);const bit=Math.log2(g^gray((i+1)%d));out.push(["cx",controls[k-1-bit],target]);}return out;}

function grayBaseline(p,b){const n=2**b-1,out=[];for(let i=b-1;i>0;i--)out.push(["cx",i-1,i]);out.push(["x",0]);const theta=2*Math.atan2(1,Math.sqrt(p-1));for(let j=n-1;j>=0;j--){const x=gray(j),y=gray(j+1),bit=Math.log2(x^y),t=b-1-bit,controls=Array.from({length:b},(_,i)=>i).filter(i=>i!==t);let pattern=0;for(const c of controls)pattern=2*pattern+((x>>(b-1-c))&1);const angles=Array(2**(b-1)).fill(0);angles[pattern]=x&(1<<bit)?theta:-theta;out.push(...mux(angles,controls,t));}for(let i=1;i<b;i++)out.push(["cx",i-1,i]);return out;}

function scoreCircuit(p,b,gates,edges=null){check(prime(p)&&Number.isInteger(b)&&b>=1&&b<=8,"invalid circuit size");check(Array.isArray(gates)&&gates.length<=10000,"gate budget");const D=2**b,n=D-1,re=new Float64Array(D*D),im=new Float64Array(D*D);for(let i=0;i<D;i++)re[i*D+i]=1;const wire=q=>Number.isInteger(q)&&q>=0&&q<b;const mask=q=>1<<(b-1-q);let two=0;const depth=Array(b).fill(0),ent=Array(b).fill(0);for(const gate of gates){check(Array.isArray(gate));const [op,q,t]=gate;const twoq=op==="cx"||op==="cz",rotation=op==="ry"||op==="rz";if(op==="phase"){check(gate.length===2&&Number.isFinite(q)&&Math.abs(q)<=1e6,"invalid phase");const c=Math.cos(q),s=Math.sin(q);for(let i=0;i<re.length;i++){const a=re[i],v=im[i];re[i]=c*a-s*v;im[i]=s*a+c*v;}continue;}check(["x","h","ry","rz","cx","cz"].includes(op)&&wire(q),"invalid gate/wire");check(gate.length===(twoq||rotation?3:2),"gate arity");if(rotation)check(Number.isFinite(t)&&Math.abs(t)<=1e6,"invalid angle");if(twoq){check(wire(t)&&q!==t,"invalid two-qubit operands");if(edges!==null)check(edges.some(([a,z])=>(q===a&&t===z)||(q===z&&t===a)),"nonadjacent gate");two++;depth[q]=depth[t]=Math.max(depth[q],depth[t])+1;ent[q]=ent[t]=Math.max(ent[q],ent[t])+1;}else depth[q]++;const m=mask(q);if(op==="rz"||op==="cz"){for(let i=0;i<D;i++){let theta=op==="rz"?((i&m)?t/2:-t/2):((i&m)&&(i&mask(t))?Math.PI:0);const c=Math.cos(theta),s=Math.sin(theta);for(let k=i*D;k<(i+1)*D;k++){const a=re[k],v=im[k];re[k]=c*a-s*v;im[k]=s*a+c*v;}}continue;}const r=twoq?mask(t):m;for(let i=0;i<D;i++){if(i&r||twoq&&!(i&m))continue;const j=i|r;for(const arr of [re,im])for(let k=0;k<D;k++){const a=i*D+k,z=j*D+k,u=arr[a],v=arr[z];if(op==="h"){arr[a]=(u+v)/Math.sqrt(2);arr[z]=(u-v)/Math.sqrt(2);}else if(op==="ry"){const c=Math.cos(t/2),s=Math.sin(t/2);arr[a]=c*u-s*v;arr[z]=s*u+c*v;}else{arr[a]=v;arr[z]=u;}}}}
let squared=0,max=0;for(let i=0;i<D;i++)for(let j=0;j<D;j++){const k=i*D+j,e=Math.hypot(re[k]-qEntry(p,n,i,j),im[k]);squared+=e*e;max=Math.max(max,e);}const f=Math.sqrt(squared);return {p,b,columns:D,gates:gates.length,two_qubit_gates:two,depth:Math.max(...depth),two_qubit_depth_ignoring_single_qubit_gates:Math.max(...ent),max_entry_error:max,frobenius_error:f,accepted_exact:f<=1e-9};}

function runAudit(){const cases=[];let nttChecks=0,maxTree=0,maxRadial=0,maxLeak=0,maxQ=0;for(const [p,top] of [[2,7],[3,4],[5,3],[7,2]])for(let n=1;n<=top;n++){const N=p**n,g=Array.from({length:n+1},(_,j)=>j%2?-(j+1):j+1);for(const gains of [g,Array.from(g,(_,j)=>n-j),Array.from(g,()=>1)])nttChecks+=exactNTT(p,n,gains).checks;const x=Float64Array.from({length:N},(_,i)=>Math.sin((i+1)*.723)+.11*i/N),rad=Float64Array.from({length:n+1},(_,j)=>Math.cos((j+1)*.613));const t=maxdiff(treeFilter(p,n,g,x),denseFilter(p,n,g,x));const r=maxdiff(treeFilter(p,n,g,embed(p,n,rad)),embed(p,n,radialFilter(p,n,g,rad)));let qe=0;for(let j=0;j<=n;j++){const basis=Float64Array.from({length:n+1},(_,i)=>i===j?1:0);qe=Math.max(qe,maxdiff(qApply(p,n,basis),Float64Array.from({length:n+1},(_,i)=>qEntry(p,n,i,j))));}const V=Float64Array.from({length:N},(_,i)=>.2*orderLabel(i,p,n)+.07*Math.sin(i*1.3)),l=phaseLeakage(p,n,V);let e=0;for(let j=0;j<=n;j++){const u=embed(p,n,Float64Array.from({length:n+1},(_,k)=>j===k?1:0)),a=Float64Array.from(u,(z,i)=>z*Math.cos(V[i])),b=Float64Array.from(u,(z,i)=>z*Math.sin(V[i])),ar=embed(p,n,compress(p,n,a)),br=embed(p,n,compress(p,n,b));let s=0;for(let i=0;i<N;i++)s+=(a[i]-ar[i])**2+(b[i]-br[i])**2;e=Math.max(e,Math.abs(s-l.leak[j]),Math.abs(l.leak[j]-(1-l.re[j]**2-l.im[j]**2)));}check(Math.max(t,r,qe,e)<1e-10,"numerical cross-check");check(l.operator_norm<=l.generator_norm+1e-12,"Duhamel phase bound");maxTree=Math.max(maxTree,t);maxRadial=Math.max(maxRadial,r);maxQ=Math.max(maxQ,qe);maxLeak=Math.max(maxLeak,e);cases.push({p,n,N,tree_error:t,radial_error:r,q_error:qe,leakage_identity_error:e,leakage:l.operator_norm,generator_bound:l.generator_norm});}
const g=Array.from({length:6},(_,j)=>j%2?-1:1);const causal={alternating_natural:causalProbe(2,5,g),alternating_digit_reverse:causalProbe(2,5,g,true),monotone_natural:causalProbe(2,5,[1,.8,.6,.4,.2,0])};check(causal.alternating_digit_reverse.lower_estimate>1.1,"expected norm inflation");check(causal.monotone_natural.certified_analytic_upper<=1+1e-12);const circuits=[];for(const p of [2,3,5])for(let b=1;b<=5;b++){const s=scoreCircuit(p,b,grayBaseline(p,b));check(s.accepted_exact,"Gray baseline rejected");circuits.push(s);}check(!scoreCircuit(2,3,[]).accepted_exact,"empty circuit accepted");check(!scoreCircuit(2,3,[...grayBaseline(2,3),["phase",.01]]).accepted_exact,"phase error accepted");for(const bad of [[["cx",0,0]],[["cx",0,3]],[["ry",0,NaN]],[["h",0,1]],[["ccx",0,1,2]]]){let rejected=false;try{scoreCircuit(2,3,bad);}catch{rejected=true;}check(rejected,"malformed circuit accepted");}return {scope:"DETERMINISTIC_CPU_ONLY_EXACT_MODULAR_AND_NUMERICAL",cases:cases.length,ntt_coefficients_checked:nttChecks,max_tree_error:maxTree,max_radial_error:maxRadial,max_q_factorization_error:maxQ,max_phase_leakage_identity_error:maxLeak,causal,circuit_cases:circuits.length,circuit_columns:circuits.reduce((a,s)=>a+s.columns,0),max_circuit_frobenius_error:Math.max(...circuits.map(s=>s.frobenius_error)),negative_circuit_controls:7,circuits,prime_power_cases:cases};}

export {treeFilter,radialFilter,qApply,qEntry,exactNTT,phaseLeakage,causalBound,scoreCircuit,grayBaseline,runAudit};
