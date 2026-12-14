// Standalone replay of the evaluation-row implications and counts.
import { readFileSync } from "node:fs";
const ev=JSON.parse(readFileSync(new URL("evidence.json", import.meta.url), "utf8"));
const ck=(b,m)=>{if(!b)throw Error(m)},deg=a=>a.toString(2).length-1;
const rank=rows=>{const p=new Map();for(let a of rows)while(a){const k=deg(a),v=p.get(k);if(v===undefined){p.set(k,a);break;}a^=v;}return p.size};
let count=0;
for(const c of ev.cases){
  const E=c.equal_rows.map(BigInt),r=rank(E);
  ck(r===c.equal_rank&&r===rank(c.labels[0].rows.map(BigInt)),"distinguished rank");
  ck(rank([...E,...c.labels[0].rows.map(BigInt)])===r,"distinguished row space");
  for(const l of c.labels){
    const rows=l.rows.map(BigInt);
    ck(rank(rows)===l.rank&&l.combination_indices.length===E.length,"label rank");
    for(const [j,inds] of l.combination_indices.entries()){
      ck(inds.every(i=>Number.isInteger(i)&&i>=0&&i<rows.length),"source indices");
      ck(inds.reduce((a,i)=>a^rows[i],0n)===E[j],"exact XOR implication");count++;
    }
  }
  const expected=(1n<<BigInt(c.dimension))-(1n<<BigInt(c.dimension-r));
  ck(expected.toString()===c.full_weight_count,"rank count");
}
ck(count===1252,"certificate count");
console.log("SHTUKA-TENSOR-14 row inclusions: PASS ("+count+")");
