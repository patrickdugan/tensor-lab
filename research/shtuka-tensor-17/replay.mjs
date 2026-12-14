// Independent original-count certificate replay, Node >=18.
import {readFileSync} from 'node:fs';
function verify(e,packed,certs,parent){
 const ck=(b,m)=>{if(!b)throw Error(m)};
 const choose=(n,k)=>{if(k<0||k>n)return 0;let r=1;for(let j=1;j<=k;j++)r=r*(n+1-j)/j;return r;};
 const wt=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
 const highest=x=>x.toString(2).length-1;
 const insert=(p,a)=>{while(a){const j=highest(a),b=p.get(j);if(b===undefined){p.set(j,a);return true;}a^=b;}return false;};
 const contains=(p,a)=>{while(a){const b=p.get(highest(a));if(b===undefined)return false;a^=b;}return true;};
 const valid=(a,n,k,d)=>{
   if(wt(a)!==k||a<0||a>=1<<n)return false;
   if(d===0)return a===(1<<k)-1;
   if(n===k+d)return true;
   const bit=1<<(n-1);
   return a&bit?valid(a^bit,n-1,k-1,d-1):valid(a,n-1,k,d);
 };
 let masks=0;
 for(const b of packed){
   const k=b.k,nb=k===10?19:20,sk=k===10?9:k,deg=k===10?5:Math.min(k,6);
   ck(b.masks.length===5*choose(nb,deg),"packed sample size");
   const seen=new Set();
   for(let i=0;i<b.masks.length;i+=5){
     const a=parseInt(b.masks.slice(i,i+5),16);
     ck(Number.isInteger(a)&&!seen.has(a),"sample mask unique");seen.add(a);
     ck(k===10?Boolean(a&(1<<19))&&valid(a^(1<<19),nb,sk,deg):valid(a,nb,sk,deg),"recursive sample membership");
     masks++;
   }
   ck(seen.size===e.blockSizes.find(x=>x.k===k).compressed,"block sample size");
 }
 ck(masks===94184&&e.rawDimension-masks===e.uniformCountFactorPower,"universal sample count");
 const ks=[0,2,4,6,8,10],width=k=>k===10?3:Math.min(k,6)+1;
 const target=Object.fromEntries(ks.map(k=>[k,0n]));
 for(let [i,j] of parent.relation.support_pairs){
   if(i+j>10){i=14-i;j=6-j;}
   const k=i+j;if(k===10&&j>3)j=6-j;
   ck(j<width(k),"target count pair");
   target[k]^=1n<<BigInt(j);
 }
 // Bind the generator's transformed target to the independently
 // recovered original count coordinates, including the folded center.
 const chooseParity=(j,l)=>Number(l<=j&&(j&l)===l);
 for(const k of ks){
   const ds=k===10?[1,3,5]:Array.from({length:width(k)},(_,i)=>i);
   const m=ds.map((l,i)=>{let a=0;for(let j=0;j<width(k);j++)if((target[k]>>BigInt(j))&1n){
     const v=k===10?[[1,0,1],[0,1,0],[0,0,1]][i][j]:chooseParity(j,l);
     a^=v;
   }return a;});
   ck(JSON.stringify(m)===JSON.stringify(e.target[k]),"target basis crosscheck "+k);
 }
 // Original one-hot count coordinates, not the generator's moment basis.
 function col(t,k,pm,c){
   const q=1<<t,w=width(k);let a=0n;
   for(let u=0;u<q;u++){
     let j=c;for(let i=0;i<t;i++)j+=(pm>>(2*i+((u>>i)&1)))&1;
     if(k===10){j=Math.min(j,6-j);if(j===3)continue;}
     ck(j>=0&&j<w,"count coordinate");a|=1n<<BigInt(j*q+u);
   }return a;
 }
 const targetVec=(k,q)=>{let v=0n;for(let j=0;j<width(k);j++)if((target[k]>>BigInt(j))&1n)v|=((1n<<BigInt(q))-1n)<<BigInt(j*q);return v;};
 let witnessCount=0,blocks=0;
 const seen=new Set();
 for(const s of certs){
   const t=s.t,k=s.k,q=1<<t,key=t+"/"+k,p=new Map();
   ck(t>=0&&t<=6&&ks.includes(k)&&!seen.has(key),"cube block");seen.add(key);
   const degs=k===10?[1,3,5]:Array.from({length:width(k)},(_,i)=>i);
   const expected=degs.reduce((a,l)=>a+Array.from({length:Math.min(t,l)+1},(_,j)=>choose(t,j)).reduce((s,v)=>s+v,0),0);
   const record=e.cube[t].blocks.find(r=>r.k===k);
   ck(s.witness.length===expected&&record.rank===expected,"cube rank upper");
   const wseen=new Set();
   for(const [pm,c] of s.witness){
     const rem=k-wt(pm)-c,ky=pm+"/"+c;
     ck(Number.isInteger(pm)&&pm>=0&&pm<1<<(2*t)&&Number.isInteger(c)&&c>=0&&c<=6-t&&rem>=0&&rem<=14-t&&!wseen.has(ky),"profile realizable");
     wseen.add(ky);
     ck(insert(p,col(t,k,pm,c)),"independent original-count columns");witnessCount++;
   }
   ck(p.size===expected&&contains(p,targetVec(k,q)),"original target attainable");blocks++;
 }
 ck(blocks===42&&witnessCount===1808,"cube witness coverage");
 // Independent subset rank replay: restrict monomial *columns* to a
 // label subset, whereas exact.mjs eliminates the evaluation rows.
 let subsets=0;
 const mult=[5,5,4,4,3,3,2];
 for(const r of e.union){
   const t=r.t,q=1<<t,cols=Array.from({length:q},(_,j)=>{
     let m=0;for(let u=0;u<q;u++)if((u&j)===j)m|=1<<u;return m;
   });
   let num=0n;const hist={};
   for(let mask=1;mask<1<<q;mask++){
     let rank=0;
     for(let l=0;l<=6;l++){
       let d=0;
       if(l>=t)d=wt(mask);
       else{
         const p=new Map();
         for(let j=0;j<q;j++)if(wt(j)<=l)insert(p,BigInt(cols[j]&mask));
         d=p.size;
       }
       rank+=mult[l]*d;
     }
     const m=1n<<BigInt(r.denPower-rank),size=wt(mask);num+=size%2?m:-m;
     const key=size+"/"+rank;hist[key]=(hist[key]||0)+1;subsets++;
   }
   ck(num.toString()===r.numerator&&Object.keys(hist).length===Object.keys(r.rankHistogram).length,"exact union count");
   for(const [k,v] of Object.entries(hist))ck(v===r.rankHistogram[k],"rank histogram");
 }
 ck(subsets===65809,"subfamily coverage");
 return {status:"PASS",sampleMasks:masks,independentOriginalCountColumns:witnessCount,cubeBlocks:blocks,independentSubfamilyRanks:subsets,uniformCountFactorPower:e.uniformCountFactorPower};
}
const read=name=>JSON.parse(readFileSync(new URL(name,import.meta.url),"utf8"));
console.log(JSON.stringify(verify(read("evidence.json"),read("sample-words.json"),read("cube-rank-witnesses.json"),read("../shtuka-tensor-15/evidence.json")),null,2));
