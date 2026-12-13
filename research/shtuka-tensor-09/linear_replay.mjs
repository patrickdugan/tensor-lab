// Recheck the row-space certificates from the raw binary fiber equations.
import { readFileSync } from "node:fs";
const read = name => JSON.parse(readFileSync(new URL(name, import.meta.url), "utf8"));
const evidence=read("evidence.json"), cert=read("linear_certificates.json");
const ck=(b,m)=>{if(!b)throw Error(m)};
const bit=(a,i)=>Boolean((a>>BigInt(i))&1n);
let count=0;
for(const [idx,s] of evidence.stable.systems.find(r=>r.N===2&&r.h===5).systems.entries()){
  const raw=s.raw_fiber_rows.map(a=>BigInt("0x"+a)),rows=[];
  for(let axis=0;axis<2;axis++){
    const step=3**axis;
    for(let pos=0;pos<9;pos++)if(Math.floor(pos/step)%3===0)for(const rr of raw){
      let row=0n;for(let d=0;d<3;d++)for(let j=0;j<5;j++)if(bit(rr,d*5+j))row|=1n<<BigInt((pos+d*step)*5+j);
      rows.push(row);
    }
  }
  const c=cert.cases[idx];
  ck(c.divisor===s.divisor && rows.length===c.source_rows.length && rows.every((r,i)=>r===BigInt(c.source_rows[i])),"source equations");
  let targets=[];
  if(idx===0){
    targets=Array(9).fill(0n);const degrees=[0,1,2,0,1],ys=[0,0,0,1,1];
    for(const [pos,power] of [[0,0],[1,1],[3,1],[4,2]])for(let j=0;j<5;j++)targets[(ys[j]?5:0)+degrees[j]+power]|=1n<<BigInt(5*pos+j);
  } else targets=Array.from({length:45},(_,j)=>1n<<BigInt(j));
  ck(targets.length===c.certificates.length,"target count");
  for(const [i,v] of c.certificates.entries()){
    ck(BigInt(v.target)===targets[i],"target equation");
    ck(v.indices.every(j=>Number.isInteger(j)&&j>=0&&j<rows.length),"source index");
    ck(v.indices.reduce((r,j)=>r^rows[j],0n)===targets[i],"row-space implication");
    count++;
  }
}
ck(count===99,"certificate count");
console.log("SHTUKA-TENSOR-09 row-span certificates: PASS ("+count+")");
