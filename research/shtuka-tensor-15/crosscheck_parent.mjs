// Compare the cover-model ranks against the independent raw solver of study 14.
import { readFileSync } from "node:fs";
const ev=JSON.parse(readFileSync(new URL("evidence.json",import.meta.url),"utf8"));
const old=JSON.parse(readFileSync(new URL("../shtuka-tensor-14/evidence.json",import.meta.url),"utf8"));
const ck=(b,m)=>{if(!b)throw Error(m)};
let n=0,labels=0;
for(const c of old.cases){
 const r=ev.cases.find(a=>a.N===c.N&&a.twist===c.twist);
 ck(r&&r.equal_rank===c.equal_rank&&!r.failed_hamming_weights.length,"equal rank and dominance");
 for(const [w,rs] of Object.entries(c.rank_by_hamming)){
  ck(rs.length===1&&rs[0]===r.ranks[Number(w)],"Hamming rank");
  labels++;
 }
 const d=BigInt(c.dimension),q=BigInt(r.equal_rank);
 ck(((1n<<d)-(1n<<(d-q))).toString()===c.full_weight_count,"exact count");
 n++;
}
ck(n===8&&labels===48,"comparison coverage");
console.log("SHTUKA-TENSOR-15 parent crosscheck: PASS ("+n+" spaces, "+labels+" Hamming ranks)");
