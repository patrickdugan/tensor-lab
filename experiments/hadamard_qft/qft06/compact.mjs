// HAD-QFT-06 compact residue trie, exact subgroup hopping identities; binary64 execution.
function requireOK(v,m="assertion"){if(!v)throw Error(m);}

function prime(p){if(!Number.isInteger(p)||p<2)return false;for(let i=2;i*i<=p;i++)if(p%i===0)return false;return true;}

function dim(p,n,s){return s===0?n+1:p**s+(n-s)*(p-1)*p**(s-1);}

function key(j,r){return j+":"+r;}

function makeTree(p,n,s){requireOK(prime(p)&&Number.isInteger(n)&&n>=1&&Number.isInteger(s)&&s>=1&&s<=n,"domain");requireOK(Number.isSafeInteger(dim(p,n,s))&&dim(p,n,s)<=200000,"dimension limit");const nodes=[{depth:0,a:-1,r:0,k:0,parent:-1}],leaves=[];for(let i=0;i<nodes.length;i++){const x=nodes[i],{depth,a,r,k}=x;if(depth===n||a>=0&&k===s){x.leaf=leaves.length;leaves.push({j:a<0?0:n-a,r,depth,node:i});continue;}x.first=nodes.length;for(let t=0;t<p;t++){const nz=a>=0,first=!nz&&t!==0;nodes.push({depth:depth+1,a:nz?a:first?depth:-1,r:nz?r+t*p**k:first?t:0,k:nz?k+1:first?1:0,parent:i});}}requireOK(leaves.length===dim(p,n,s)&&nodes.length===(p*leaves.length-1)/(p-1),"tree size");const index=new Map(leaves.map((x,i)=>[key(x.j,x.r),i]));return {p,n,s,nodes,leaves,index,d:leaves.length};}

function makeLevel(p,n,s){const tree=makeTree(p,n,Math.max(1,s));if(s>0)return {...tree,tree};const leaves=Array.from({length:n+1},(_,j)=>({j,r:0}));return {p,n,s,d:n+1,tree,leaves,index:new Map(leaves.map((x,i)=>[key(x.j,0),i]))};}

function link(coarse,fine){requireOK(coarse.p===fine.p&&coarse.n===fine.n&&coarse.s<=fine.s,"incompatible levels");const ids=new Int32Array(fine.d),counts=new Int32Array(coarse.d);for(let i=0;i<fine.d;i++){const {j,r}=fine.leaves[i],k=coarse.s===0?0:r%coarse.p**Math.min(j,coarse.s),v=coarse.index.get(key(j,k));requireOK(v!==undefined,"missing parent");ids[i]=v;counts[v]++;}requireOK(counts.every(c=>c>0),"empty parent");return {ids,counts};}

function lift(y,L){requireOK(y.length===2*L.counts.length);const z=new Float64Array(2*L.ids.length);for(let i=0;i<L.ids.length;i++){const k=L.ids[i],w=1/Math.sqrt(L.counts[k]);z[2*i]=y[2*k]*w;z[2*i+1]=y[2*k+1]*w;}return z;}

function restrict(y,L){requireOK(y.length===2*L.ids.length);const z=new Float64Array(2*L.counts.length);for(let i=0;i<L.ids.length;i++){const k=L.ids[i],w=1/Math.sqrt(L.counts[k]);z[2*k]+=y[2*i]*w;z[2*k+1]+=y[2*i+1]*w;}return z;}

function treeHop(T,y,g){requireOK(y.length===2*T.d&&g.length===2*(T.n+1),"length");const {nodes,leaves,p}=T,z=new Float64Array(2*nodes.length),out=new Float64Array(y.length),carry=new Float64Array(z.length),w=1/Math.sqrt(p);for(let i=0;i<leaves.length;i++){let j=leaves[i].node;z[2*j]=y[2*i];z[2*j+1]=y[2*i+1];}for(let i=nodes.length-1;i>0;i--){let j=nodes[i].parent;z[2*j]+=w*z[2*i];z[2*j+1]+=w*z[2*i+1];}for(let i=0;i<nodes.length;i++){const x=nodes[i],k=2*x.depth,a=g[k]-(x.leaf===undefined?g[k+2]:0),b=g[k+1]-(x.leaf===undefined?g[k+3]:0),u=z[2*i],v=z[2*i+1];let re=carry[2*i]+a*u-b*v,im=carry[2*i+1]+a*v+b*u;if(x.leaf!==undefined){out[2*x.leaf]=re;out[2*x.leaf+1]=im;}else for(let j=x.first;j<x.first+p;j++){carry[2*j]=w*re;carry[2*j+1]=w*im;}}return out;}

function hop(L,y,g){if(L.s>0)return treeHop(L.tree,y,g);const R=link(L,L.tree);return restrict(treeHop(L.tree,lift(y,R),g),R);}

function norm(y){let z=0;for(const x of y)z+=x*x;return Math.sqrt(z);}

function diff(a,b){requireOK(a.length===b.length);let z=0;for(let i=0;i<a.length;i++)z+=(a[i]-b[i])**2;return Math.sqrt(z);}

function gains(n,t){return Float64Array.from({length:2*(n+1)},(_,i)=>i%2?-Math.sin(t*Math.floor(i/2)):Math.cos(t*Math.floor(i/2)));}

function phaseDescriptor(p,n,step,scale){const s=Math.min(n,1+step%3);return {s,phase:(j,r)=>j===0?0:.15*Math.sin((j+1)*(step+1)*.37)+scale*(.65*Math.sin(2*Math.PI*r/p**Math.min(j,s)+.2*step)+.35*Math.cos(.41*(j+1)*(r+1)))};}

function phaseMoments(L,F,desc){requireOK(F.s>=desc.s&&F.s>=L.s,"phase source resolution");const z=new Float64Array(2*L.d),loss=new Float64Array(L.d);if(L.s>=desc.s){for(let i=0;i<L.d;i++){const {j,r}=L.leaves[i],a=desc.phase(j,r%L.p**Math.min(j,desc.s));z[2*i]=Math.cos(a);z[2*i+1]=Math.sin(a);}return {z,loss,visits:L.d};}const map=link(L,F),v=new Float64Array(2*F.d);for(let i=0;i<F.d;i++){const {j,r}=F.leaves[i],k=map.ids[i],a=desc.phase(j,r%F.p**Math.min(j,desc.s));v[2*i]=Math.cos(a);v[2*i+1]=Math.sin(a);z[2*k]+=v[2*i];z[2*k+1]+=v[2*i+1];}for(let k=0;k<L.d;k++){const r=Math.hypot(z[2*k],z[2*k+1]);if(r>0){z[2*k]/=r;z[2*k+1]/=r;}else z[2*k]=1;}for(let i=0;i<F.d;i++){const k=map.ids[i];loss[k]+=((v[2*i]-z[2*k])**2+(v[2*i+1]-z[2*k+1])**2)/map.counts[k];}return {z,loss,visits:2*F.d};}

function polar(y,m){let e2=0;const z=new Float64Array(y.length);for(let i=0;i<y.length;i+=2){const c=m.z[i],s=m.z[i+1];z[i]=c*y[i]-s*y[i+1];z[i+1]=s*y[i]+c*y[i+1];e2+=m.loss[i/2]*(y[i]**2+y[i+1]**2);}return {y:z,local:Math.sqrt(e2)};}

function rng(seed){let s=seed>>>0;return()=>{s=(Math.imul(s,1664525)+1013904223)>>>0;return s/4294967296;};}

function start(d,seed){const r=rng(seed),y=Float64Array.from({length:2*d},()=>2*r()-1),z=norm(y);return Float64Array.from(y,x=>x/z);}

function runCompact(p,n,seed,scale,cap,T=12){const S=Math.min(n,3),levels=Array.from({length:S+1},(_,s)=>makeLevel(p,n,s)),G=gains(n,.417),maps=new Map(),get=(a,b)=>{const k=a+":"+b;if(!maps.has(k))maps.set(k,link(levels[a],levels[b]));return maps.get(k);};let s=0,y=start(n+1,seed),bound=0,work=0,inspected=0,peak=y.length/2,history=[];for(let step=0;step<T;step++){const desc=phaseDescriptor(p,n,step,scale),u=hop(levels[s],y,G);work+=levels[s].tree.nodes.length;let accepted;for(let t=s;t<=Math.max(s,desc.s);t++){const f=Math.max(t,desc.s),pre=t===s?u:lift(u,get(s,t)),m=phaseMoments(levels[t],levels[f],desc);inspected+=m.visits;const z=polar(pre,m);if(bound+z.local<=cap+1e-10||t===Math.max(s,desc.s)){requireOK(bound+z.local<=cap+1e-10,"cap failure");accepted={t,z};break;}}requireOK(accepted,"no candidate");s=accepted.t;y=accepted.z.y;bound+=accepted.z.local;peak=Math.max(peak,levels[s].d);history.push({s,dimension:levels[s].d,bound,norm_error:Math.abs(norm(y)-1)});}return {p,n,seed,scale,cap,steps:T,dimension:levels[s].d,peak_dimension:peak,tree_node_visits:work,moment_leaf_visits:inspected,precomputed_nodes:levels.reduce((a,l)=>a+l.tree.nodes.length,0),bound,max_norm_error:Math.max(...history.map(x=>x.norm_error)),history,y,level:levels[s]};}

function fullLabels(p,n){return Array.from({length:p**n},(_,x)=>{if(x===0)return {j:0,u:0};let j=n;while(x%p===0){j--;x/=p;}return {j,u:x};});}

function embedFull(L,y){requireOK(L.n<=10&&L.p**L.n<=2048);const ls=fullLabels(L.p,L.n),ids=ls.map(({j,u})=>L.index.get(key(j,L.s===0?0:u%L.p**Math.min(L.s,j)))),c=Array(L.d).fill(0);for(const k of ids)c[k]++;const z=new Float64Array(2*ids.length);for(let i=0;i<ids.length;i++){let k=ids[i],w=1/Math.sqrt(c[k]);z[2*i]=y[2*k]*w;z[2*i+1]=y[2*k+1]*w;}return z;}

function fullKernel(p,n,g){const labels=fullLabels(p,n),N=labels.length,k=new Float64Array(2*N);for(let t=0;t<N;t++)for(let x=0;x<N;x++){const j=labels[x].j,a=2*Math.PI*x*t/N,c=Math.cos(a),s=Math.sin(a),re=g[2*j],im=g[2*j+1];k[2*t]+=(re*c-im*s)/N;k[2*t+1]+=(re*s+im*c)/N;}return k;}

function fullHop(k,x){const N=x.length/2,z=new Float64Array(x.length);for(let i=0;i<N;i++)for(let j=0;j<N;j++){const a=2*((i-j+N)%N),r=k[a],s=k[a+1],u=x[2*j],v=x[2*j+1];z[2*i]+=r*u-s*v;z[2*i+1]+=r*v+s*u;}return z;}

function fullPhase(p,n,x,desc){const ls=fullLabels(p,n),z=new Float64Array(x.length);for(let i=0;i<ls.length;i++){const {j,u}=ls[i],a=desc.phase(j,u%p**Math.min(j,desc.s)),c=Math.cos(a),s=Math.sin(a);z[2*i]=c*x[2*i]-s*x[2*i+1];z[2*i+1]=s*x[2*i]+c*x[2*i+1];}return z;}

function audit(){let maxHop=0,maxNorm=0,columns=0,levels=0,trajectories=[],large=[];for(const [p,n] of [[2,7],[3,4],[5,3],[7,2]]){const g=gains(n,.417),k=fullKernel(p,n,g);for(let s=0;s<=n;s++){const L=makeLevel(p,n,s);levels++;for(let j=0;j<L.d;j++){const e=new Float64Array(2*L.d);e[2*j]=1;const z=hop(L,e,g);maxHop=Math.max(maxHop,diff(embedFull(L,z),fullHop(k,embedFull(L,e))));maxNorm=Math.max(maxNorm,Math.abs(norm(z)-1));columns++;}}for(const seed of [11,29,57])for(const scale of [0,.01,.05,.2,.7])for(const cap of [.05,.2]){const a=runCompact(p,n,seed,scale,cap),L=makeLevel(p,n,0);let full=embedFull(L,start(n+1,seed));for(let t=0;t<a.steps;t++)full=fullPhase(p,n,fullHop(k,full),phaseDescriptor(p,n,t,scale));const error=diff(full,embedFull(a.level,a.y));requireOK(error<=a.bound+1e-9&&a.bound<=cap+1e-10,"full trajectory violation");const {y,level,history,...r}=a;trajectories.push({...r,full_error:error,dimensions:history.map(x=>x.dimension)});}}requireOK(maxHop<1e-10&&maxNorm<1e-10,"full-space audit");for(const [p,n] of [[2,127],[2,1023],[2,4095],[3,255],[3,1023],[5,127],[7,127]])for(const scale of [.05,.7]){const a=runCompact(p,n,29,scale,.2);requireOK(a.max_norm_error<1e-9&&a.bound<=.2+1e-10,"large audit");const {y,level,history,...r}=a;large.push({...r,ambient_dimension_log10:n*Math.log10(p),dimensions:history.map(x=>x.dimension)});}return {scope:"AMBIENT_FREE_COMPACT_HOP_AND_STRUCTURED_PHASES",levels,columns,max_hop_error:maxHop,max_basis_norm_error:maxNorm,trajectories,large};}

export {makeTree,makeLevel,link,lift,restrict,treeHop,hop,gains,phaseDescriptor,phaseMoments,polar,start,runCompact,audit};
