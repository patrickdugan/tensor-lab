// Independent rank-certificate replay, Node >=18.
import { readFileSync } from 'node:fs';
function verify(e,chunks,parent){
 const ck=(b,m)=>{if(!b)throw Error(m)};
 const N=20,M=38760n,dim=262144,coord=e.coordinates;
 const pop=x=>{let s=0;while(x){x&=x-1;s++;}return s};
 const parity=x=>pop(x)%2;
 const fact=n=>{let a=1n;for(let i=1;i<=n;i++)a*=BigInt(i);return a};
 const choose=(n,k)=>{let a=1n;for(let i=1;i<=k;i++)a=a*(BigInt(n)+1n-BigInt(i))/BigInt(i);return a};
 const cp=(i,j)=>{
   if(i+j===10&&i===7&&j===3)return 0n;
   if(i>14-i||(i===14-i&&j>6-j)){i=14-i;j=6-j;}
   const k=coord.findIndex(a=>a[0]===i&&a[1]===j);
   ck(k>=0,"count pair not represented");return 1n<<BigInt(k);
 };
 const target=parent.relation.support_pairs.reduce((a,[i,j])=>a^cp(i,j),0n);
 ck(target===BigInt(e.target)&&coord.length===26,"target binding to parent");
 const fpar=a=>{let s=0;while(a){a&=a-1n;s^=1;}return s};
 // Independent rank implementation uses lowest nonzero bit pivots.
 const low=a=>(a&(-a)).toString(2).length-1;
 const diag=[0,2,4,6,8].map(k=>coord.reduce((r,[i,j],l)=>r^(Math.min(i+j,20-i-j)===k?1n<<BigInt(l):0n),0n));
 const pr=[2,4,6,8,10].map(k=>coord.reduce((r,[i,j],l)=>r^(Math.min(i+j,20-i-j)===k&&((j&1)^(k===10?1:0))?1n<<BigInt(l):0n),0n));
 ck(JSON.stringify(diag.map(a=>"0x"+a.toString(16)))===JSON.stringify(e.diagonalRows),"diagonal rows");
 ck(JSON.stringify(pr.map(a=>"0x"+a.toString(16)))===JSON.stringify(e.parityRows),"parity rows");
 ck(diag.map(r=>fpar(r&target)).join(",")==="0,0,1,1,1"&&pr.map(r=>fpar(r&target)).join(",")==="0,1,0,1,1","target functionals");
 const independent=new Map();
 for(let a of [...diag,...pr]){
   while(a&&independent.has(low(a)))a^=independent.get(low(a));
   ck(a!==0n,"independent constraints");independent.set(low(a),a);
 }
 const genPerm=n=>{const out=[];function rec(a){if(a.length===n){out.push(a);return;}for(let j=0;j<n;j++)if(!a.includes(j))rec([...a,j]);}rec([]);return out;};
 const perms=Array.from({length:5},(_,q)=>genPerm(q));
 const transform=(s,p)=>{const t=Array(s.length).fill(0);for(let m=0;m<s.length;m++){
   let n=0;for(let j=0;j<p.length;j++)if(m&(1<<j))n|=1<<p[j];t[n]=s[m];
 }return t.map(a=>a.toString(21)).join("");};
 const seen=Array.from({length:5},()=>new Set());
 const counts=Array(5).fill(0n),sums=Array(5).fill(0n),hist=Array.from({length:5},()=>new Map()),profiles=Array(5).fill(0),examined=Array(5).fill(0),pivots=Array(5).fill(0);
 let certificates=0,columnChecks=0,constraintChecks=0;
 const chunksCases=chunks.flatMap(a=>a.cases);
 for(const c of chunksCases){
   const q=c.order,s=[...c.key].map(v=>parseInt(v,21)),n=1<<q;
   ck(q>=1&&q<=4&&s.length===n&&s.every(v=>Number.isInteger(v)&&v>=0)&&s.reduce((a,b)=>a+b,0)===N,"shape");
   ck(!seen[q].has(c.key),"duplicate orbit");seen[q].add(c.key);
   for(let i=0;i<q;i++){
     ck(s.reduce((a,v,j)=>a+((j>>i&1)?v:0),0)===6,"marginal");
     for(let j=0;j<i;j++)ck(s.reduce((a,v,k)=>a+((k>>i&1)&&(k>>j&1)?v:0),0)<6,"distinct");
   }
   const orbit=[...new Set(perms[q].map(p=>transform(s,p)))].sort();
   ck(orbit[0]===c.key&&orbit.length===c.orbitSize,"canonical orbit");
   const factorial=fact(N),cellFact=s.reduce((a,v)=>a*fact(v),1n);
   ck(factorial%cellFact===0n,"multinomial");
   const ordered=(factorial/cellFact)*BigInt(orbit.length);
   ck(ordered%fact(q)===0n,"free label action");
   const count=ordered/fact(q);
   ck(count.toString()===c.families,"family count");
   counts[q]+=count;
   const dep=[];
   for(let mask=1;mask<n;mask++){
     let odd=0;for(let i=0;i<n;i++)if(parity(i&mask))odd+=s[i];
     if(odd===0||odd===20)dep.push({mask,constant:odd===20?1:0,arity:pop(mask)});
   }
   ck(dep.length<=1&&dep.every(a=>a.arity===3&&a.constant===0||a.arity===4),"dependency shape");
   ck(JSON.stringify(dep[0]??null)===JSON.stringify(c.dependency),"dependency record");
   const kind=!dep.length?"generic":dep[0].arity===3?"triangle":dep[0].constant?"xor_all":"xor_empty";
   const upper=5+21*q-(kind==="triangle"?4:kind==="generic"?0:5);
   ck(c.kind===kind&&c.rank===upper&&c.consistent===(kind!=="triangle"),"rank bound and target test");
   // Verify the upper bound's explicit linear constraints themselves
   // have the required independent rank (not merely the stated number).
   const constraints=[];
   for(let j=1;j<q;j++)for(const r of diag)constraints.push(r^(r<<BigInt(26*j)));
   if(dep.length)for(const r of pr.slice(0,dep[0].arity===3?4:5)){
     let row=0n;for(let j=0;j<q;j++)if(dep[0].mask&(1<<j))row^=r<<BigInt(26*j);
     constraints.push(row);
   }
   const cpiv=new Map();
   for(let r of constraints){
     while(r&&cpiv.has(low(r)))r^=cpiv.get(low(r));
     ck(r!==0n,"independent upper constraints");cpiv.set(low(r),r);constraintChecks++;
   }
   ck(cpiv.size===26*q-upper,"upper rank");
   let targetStack=0n;for(let j=0;j<q;j++)targetStack|=target<<BigInt(26*j);
   ck(constraints.every(r=>!fpar(r&targetStack))===c.consistent,"target consistency by analytic constraints");
   const total=s.reduce((a,v)=>a*(v+1),1),even=(total+(s.every(a=>a%2===0)?1:0))/2;
   ck(c.totalEven===even&&c.examined>=upper&&c.examined<=even,"profile count");
   profiles[q]+=even;examined[q]+=c.examined;pivots[q]+=upper;
   ck(c.pivots.length===upper*4,"witness encoding");
   const rank=new Map(),witnesses=new Set();
   for(let z=0;z<upper;z++){
     const idx=parseInt(c.pivots.slice(z*4,z*4+4),36);
     ck(Number.isInteger(idx)&&idx>=0&&idx<total&&!witnesses.has(idx),"profile index");
     witnesses.add(idx);
     let a=idx,k=0;const v=Array(q).fill(0);
     for(let i=0;i<n;i++){
       const m=a%(s[i]+1);a=Math.floor(a/(s[i]+1));k+=m;
       for(let j=0;j<q;j++)if(i&(1<<j))v[j]+=m;
     }
     ck(a===0&&k%2===0,"valid even selection");
     let col=0n;for(let j=0;j<q;j++)col|=cp(k-v[j],v[j])<<BigInt(26*j);
     ck(constraints.every(r=>!fpar(r&col)),"column satisfies constraints");
     while(col&&rank.has(low(col)))col^=rank.get(low(col));
     ck(col!==0n,"independent witness column");rank.set(low(col),col);columnChecks++;
   }
   ck(rank.size===upper,"attained upper");
   let r=targetStack;while(r&&rank.has(low(r)))r^=rank.get(low(r));
   ck((r===0n)===c.consistent,"target span");
   if(c.consistent)sums[q]+=count<<BigInt(89-upper);
   const hk=kind+"/"+upper+"/"+c.consistent;
   const hv=hist[q].get(hk)??{count:0n,orbits:0};hv.count+=count;hv.orbits++;hist[q].set(hk,hv);
   certificates++;
 }
 for(let q=1;q<=4;q++){
   ck(counts[q]===choose(M,q),"orbit coverage by total count");
   const a=e.orderSummaries[q-1];
   ck(seen[q].size===a.orbits&&counts[q].toString()===a.families&&sums[q].toString()===a.momentNumeratorOver2pow89,"summary moments");
   ck(profiles[q]===a.totalEvenProfiles&&examined[q]===a.examinedProfiles&&pivots[q]===a.independentColumns,"profile totals");
   ck(a.histogram.length===hist[q].size,"histogram shape");
   for(const h of a.histogram){const g=hist[q].get(h.kind+"/"+h.rank+"/"+h.consistent);ck(g&&g.orbits===h.orbits&&g.count.toString()===h.families,"histogram");}
 }
 const [S1,S2,S3,S4]=sums.slice(1),lo=S1-S2+S3-S4,hi=S1-S2+S3,base=31n*(1n<<84n);
 ck(lo.toString()===e.bonferroni.epsilonLower&&hi.toString()===e.bonferroni.epsilonUpper,"Bonferroni");
 ck((base-hi).toString()===e.bonferroni.fullLower&&(base-lo).toString()===e.bonferroni.fullUpper,"full-weight interval");
 ck(certificates===e.totalOrbitTypes&&columnChecks===e.independentColumns&&e.sectionDimension===dim,"receipt totals");
 return {status:"PASS",orbitCertificates:certificates,independentColumns:columnChecks,independentUpperConstraints:constraintChecks,orders:seen.slice(1).map(a=>a.size),fullLower:e.bonferroni.fullLower,fullUpper:e.bonferroni.fullUpper};
}
const read=name=>JSON.parse(readFileSync(new URL(name,import.meta.url),"utf8"));
const result=verify(read("evidence.json"),Array.from({length:7},(_,i)=>read("rank-certificates-"+i+".json")),read("../shtuka-tensor-15/evidence.json"));
console.log(JSON.stringify(result,null,2));
