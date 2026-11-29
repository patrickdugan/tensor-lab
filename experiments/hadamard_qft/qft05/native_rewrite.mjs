// Native CZ pair-conjugation rewrite; preserves exported circuit phase.
import {readFileSync,writeFileSync} from 'node:fs';
function check(ok,m){if(!ok)throw Error(m??"failed");}

function angle(s){if(/^[+-]?(?:\d+\.?\d*|\.\d+)(?:e[+-]?\d+)?$/i.test(s))return Number(s);const m=s.match(/^(-?)(?:(\d+)\*)?pi(?:\/(\d+))?$/);check(m,"unparsed angle "+s);return (m[1]?-1:1)*Number(m[2]??1)*Math.PI/Number(m[3]??1);}

function parse(s){const lines=s.trim().split(/\r?\n/),bars=lines.map((l,i)=>l.startsWith("barrier ")?i:-1).filter(i=>i>=0);check(bars.length===2,"expected barriers");const wires=[...lines[bars[0]].matchAll(/q\[(\d+)\]/g)].map(m=>Number(m[1]));check(wires.length===7&&new Set(wires).size===7);const gs=lines.slice(bars[0]+1,bars[1]).map(l=>{let m=l.match(/^(x|sx|rz)(?:\(([^)]+)\))? q\[(\d+)\];$/);if(m){let q=wires.indexOf(Number(m[3]));check(q>=0&&((m[1]==="rz")===!!m[2]));return m[1]==="rz"?["rz",q,angle(m[2])]:[m[1],q];}m=l.match(/^cz q\[(\d+)\], q\[(\d+)\];$/);check(m,"unparsed "+l);let q=wires.indexOf(Number(m[1])),t=wires.indexOf(Number(m[2]));check(q>=0&&t>=0&&q!==t);return ["cz",Math.min(q,t),Math.max(q,t)];});return {wires,gs,header:lines.slice(0,bars[0]+1),tail:lines.slice(bars[1])};}

function gateMatrix(g){if(g[0]==="x")return [0,0,1,0,1,0,0,0];if(g[0]==="sx")return [.5,.5,.5,-.5,.5,-.5,.5,.5];if(g[0]==="rz"){let a=g[2]/2;return [Math.cos(a),-Math.sin(a),0,0,0,0,Math.cos(a),Math.sin(a)];}throw Error("bad local");}

function mul(A,B){const C=Array(8).fill(0);for(let i=0;i<2;i++)for(let j=0;j<2;j++)for(let k=0;k<2;k++){let a=2*(i*2+k),b=2*(k*2+j),c=2*(i*2+j);C[c]+=A[a]*B[b]-A[a+1]*B[b+1];C[c+1]+=A[a]*B[b+1]+A[a+1]*B[b];}return C;}

function blocks(gs,n){const pending=Array.from({length:n},()=>[]),out=[];let phase=0;const flush=q=>{const raw=pending[q];if(!raw.length)return;let A=[1,0,0,0,0,0,1,0];for(const g of raw)A=mul(gateMatrix(g),A);let off=Math.hypot(A[2],A[3],A[4],A[5]),diag=Math.hypot(A[0],A[1],A[6],A[7]);out.push({kind:"local",q,raw,mono:off<=1e-12?"diag":diag<=1e-12?"anti":"no"});pending[q]=[];};for(const g of gs){if(g[0]==="phase"){phase+=g[1];continue;}if(g[0]==="cz"){flush(g[1]);flush(g[2]);out.push({kind:"cz",q:g[1],t:g[2],raw:[g]});}else pending[g[1]].push(g);}for(let q=0;q<n;q++)flush(q);return {out,phase};}

function count(gs){return gs.filter(g=>g[0]==="cz").length;}

function optimize(gs,n){let gates=gs.slice(),moves=[];for(let pass=0;pass<200;pass++){let {out,phase}=blocks(gates,n),hit=false;outer:for(let i=0;i<out.length;i++){const a=out[i];if(a.kind!=="cz")continue;let anti=0;for(let j=i+1;j<out.length;j++){const b=out[j];if(b.kind==="local"&&(b.q===a.q||b.q===a.t)){if(b.mono==="no")break;if(b.mono==="anti")anti++;}if(b.kind==="cz"&&b.q===a.q&&b.t===a.t){const result=[];for(let k=0;k<out.length;k++){if(k===i||k===j)continue;const h=out[k];result.push(...h.raw);if(k>i&&k<j&&h.kind==="local"&&h.mono==="anti"&&(h.q===a.q||h.q===a.t)){result.push(["rz",h.q===a.q?a.t:a.q,Math.PI]);phase+=Math.PI/2;}}if(phase)result.push(["phase",phase]);check(count(result)===count(gates)-2,"incorrect cancellation");moves.push({pair:[a.q,a.t],anti,interval:j-i-1});gates=result;hit=true;break outer;}}}if(!hit)break;}return {gates,moves};}

function sim(gs,n){const D=1<<n,R=new Float64Array(D*D),I=new Float64Array(D*D);for(let i=0;i<D;i++)R[i*D+i]=1;for(const g of gs){if(g[0]==="phase"){const c=Math.cos(g[1]),s=Math.sin(g[1]);for(let k=0;k<R.length;k++){const a=R[k],b=I[k];R[k]=a*c-b*s;I[k]=a*s+b*c;}continue;}const m=1<<(n-1-g[1]);if(g[0]==="cz"){const z=1<<(n-1-g[2]);for(let i=0;i<D;i++)if((i&m)&&(i&z))for(let k=i*D;k<(i+1)*D;k++){R[k]*=-1;I[k]*=-1;}continue;}const A=gateMatrix(g);for(let i=0;i<D;i++)if(!(i&m)){const j=i|m;for(let l=0;l<D;l++){const a=i*D+l,b=j*D+l,x=R[a],y=I[a],z=R[b],w=I[b];R[a]=A[0]*x-A[1]*y+A[2]*z-A[3]*w;I[a]=A[0]*y+A[1]*x+A[2]*w+A[3]*z;R[b]=A[4]*x-A[5]*y+A[6]*z-A[7]*w;I[b]=A[4]*y+A[5]*x+A[6]*w+A[7]*z;}}}return [R,I];}

function error(g,h,n){const [R,I]=sim(g,n),[S,J]=sim(h,n);let sum=0,max=0;for(let k=0;k<R.length;k++){let x=Math.hypot(R[k]-S[k],I[k]-J[k]);sum+=x*x;max=Math.max(max,x);}return {frobenius:Math.sqrt(sum),max_entry:max,columns:1<<n};}

function writeQasm(p,gs){const lines=[...p.header];for(const g of gs){if(g[0]==="phase")lines.push("gphase("+g[1]+");");else if(g[0]==="cz")lines.push("cz q["+p.wires[g[1]]+"], q["+p.wires[g[2]]+"];");else if(g[0]==="rz")lines.push("rz("+g[2]+") q["+p.wires[g[1]]+"];");else lines.push(g[0]+" q["+p.wires[g[1]]+"];");}return [...lines,...p.tail].join("\n")+"\n";}

function runNative(s){const p=parse(s),opt=optimize(p.gs,p.wires.length),e=error(p.gs,opt.gates,p.wires.length);check(count(p.gs)===199,"incumbent gate count");check(e.frobenius<=1e-9,"candidate failed full operator");const cases=[[["cz",0,1],["rz",1,.27],["cz",0,1]],[["cz",0,1],["x",0],["cz",0,2],["x",1],["cz",0,1]],[["cz",0,1],["sx",0],["cz",0,1]],[["cz",0,1],["sx",0],["sx",0],["cz",0,1]]];const controls=cases.map((g,i)=>{const a=optimize(g,3),e=error(g,a.gates,3);check(e.frobenius<1e-12&&count(a.gates)===[0,1,2,0][i],"control");return {before:count(g),after:count(a.gates),...e};});return {scope:"CPU_NATIVE_EXPORTED_QASM_EQUIVALENCE",wires:p.wires,before:count(p.gs),after:count(opt.gates),moves:opt.moves,error:e,controls,candidate:writeQasm(p,opt.gates)};}

const path="../qft01/hardware_results/qpu04_b7_r0/circuits/D_edge_basis0.qasm";
const {candidate,...receipt}=runNative(readFileSync(new URL(path,import.meta.url),'utf8'));
console.log(JSON.stringify(receipt,null,2));
if(process.argv[2]) writeFileSync(process.argv[2],candidate);
