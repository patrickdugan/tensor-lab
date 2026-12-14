// Exact evaluator and punctured dual character sum. Node >=18.
import {readFileSync} from 'node:fs';
function run(parent,relation){
 const ck=(b,m)=>{if(!b)throw Error(m)},n=20,limit=1<<20,all=limit-1;
 const pop=new Uint8Array(limit);for(let a=1;a<limit;a++)pop[a]=pop[a>>1]+(a&1);
 const ks=[0,2,4,6,8,10],labels=[];for(let a=0;a<limit;a++)if(pop[a]===6)labels.push(a);
 const target=ks.flatMap(k=>parent.target[k]).reduce((m,b,i)=>m|(b<<i),0);
 const keep=(((1<<26)-1)^((1<<15)|(1<<22)));
 const ksOffsets=[0,1,4,9,16,23],diagOffsets=[0,1,4,9,16];
 const canon=a=>pop[a]>10||pop[a]===10&&!(a&(1<<19))?a^all:a;
 const toggle=(s,a)=>s.has(a)?s.delete(a):s.add(a);
 const fromWords=words=>{const s=new Set();for(const a of words)toggle(s,canon(a));return s;};
 function transform(set,k){
   const f=new Uint8Array(limit);for(const a of set)if(pop[a]===k)f[a]=1;
   for(let b=1;b<limit;b*=2)for(let z=0;z<limit;z+=2*b)for(let j=0;j<b;j++)f[z+j]^=f[z+j+b];
   return f;
 }
 function momentMask(j,k){
   const bin=l=>Number(l<=j&&(j&l)===l);
   if(k===10)return (1^bin(1))|((bin(1)^bin(3))<<1)|((bin(2)^bin(3)^bin(4)^bin(5))<<2);
   let m=0;for(let l=0;l<=Math.min(k,6);l++)m|=bin(l)<<l;return m;
 }
 function direct(set,B){
   let m=0;for(const a of set)m^=momentMask(pop[a&B],pop[a])<<ksOffsets[pop[a]/2];return m;
 }
 let directChecks=0,zetaTransforms=0;
 function evaluate(name,set,allDirect){
   const outputs=new Uint32Array(labels.length);
   for(const k of ks){
     const f=transform(set,k);zetaTransforms++;
     for(let z=0;z<labels.length;z++){
       const B=labels[z];let m=0;
       for(let T=B;;T=(T-1)&B){if(f[T])m^=1<<pop[T];if(!T)break;}
       if(k===10){
         const b=i=>(m>>i)&1;
         m=(b(0)^b(1))|((b(1)^b(3))<<1)|((b(2)^b(3)^b(4)^b(5))<<2);
       }else m&=(1<<(Math.min(k,6)+1))-1;
       outputs[z]|=m<<ksOffsets[k/2];
     }
   }
   const diag=m=>diagOffsets.reduce((s,i,j)=>s|(((m>>i)&1)<<j),0);
   const d=diag(outputs[0]),wanted=diag(target),candidates=[],bad=[];
   let digest=2166136261;
   for(let i=0;i<labels.length;i++){
     const B=labels[i],m=outputs[i];
     ck(diag(m)===d,"common diagonal");
     if((m&keep)===(target&keep))candidates.push(B);
     if(m===target)bad.push(B);
     if(allDirect||i%5003===0){ck(m===direct(set,B),"direct moment crosscheck");directChecks++;}
     digest=Math.imul(digest^m,16777619)>>>0;
   }
   let conditional=null;
   if(d===wanted&&candidates.length<=15)conditional={num:(3n**BigInt(candidates.length)).toString(),denPower:2*candidates.length};
   return {name,sectionSupport:set.size,diag:d,targetDiag:wanted,candidates:candidates.map(a=>"0x"+a.toString(16)),additionalBad:bad.map(a=>"0x"+a.toString(16)),
      fullWeight:d!==0&&bad.length===0,conditionalGood:conditional,momentDigest:digest.toString(16)};
 }
 // Exact Fourier sum for arbitrary punctured dual spaces, with affine
 // offsets (binary bitmasks). Cap total dual dimensions for bounded replay.
 const pc=a=>{let n=0;while(a){a&=a-1n;n++;}return n;};
 const span=bs=>{let v=[0n];for(const b of bs)v=v.concat(v.map(x=>x^b));return v;};
 function fourier(q,d6,d8,off6,off8){
   ck(d6.length+d8.length<=24,"declared dual enumeration cap");
   const U=span(d6),V=span(d8),pow=Array.from({length:q+1},(_,j)=>3n**BigInt(j));let num=0n;
   ck(new Set(U).size===U.length&&new Set(V).size===V.length,"independent dual bases");
   for(const a of U)for(const b of V){const w=pc(a|b),sgn=(w+pc(a&off6)+pc(b&off8))%2;num+=(sgn?-1n:1n)*pow[q-w];}
   return {num,denPower:2*q};
 }
 let seed=0x39a9ce15;const next=()=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return seed>>>0;};
 const sparse=fromWords(relation.relation.counterexample.words);
 const sparse2=new Set(sparse);toggle(sparse2,canon(3));toggle(sparse2,canon(5));
 const dense=new Set();
 for(let a=0;a<limit;a++)if(pop[a]%2===0&&canon(a)===a&&(next()&1))dense.add(a);
 // Set the common diagonal to the nonzero target; its five coordinates
 // are the ordinary block parities.
 for(const k of ks.slice(0,-1)){
   let bit=0;for(const a of dense)if(pop[a]===k)bit^=1;
   if(bit!==parent.target[k][0])toggle(dense,(1<<k)-1);
 }
 const evaluations=[evaluate("zero",new Set(),true),evaluate("parent relation",sparse,true),evaluate("sparse perturbed",sparse2,true),evaluate("seeded dense target-diagonal",dense,false)];
 ck(evaluations[1].additionalBad.includes("0xfc000"),"parent mixed label preserved");
 let fourierTests=0,brutePairs=0;
 for(let q=1;q<=8;q++)for(let rep=0;rep<12;rep++){
   const m=(1<<q)-1,bs=[[],[]];
   for(let s=0;s<2;s++){
     const rows=new Set([0n]);for(let i=0;i<q;i++)if(next()%3===0){const a=BigInt(next()&m);if(!rows.has(a)){bs[s].push(a);for(const b of [...rows])rows.add(b^a);}}
   }
   const a=BigInt(next()&m),b=BigInt(next()&m);
   const vals=bs.map((v,s)=>Array.from({length:1<<q},(_,i)=>BigInt(i)).filter(x=>v.every(u=>pc(u&(x^(s?b:a)))%2===0)));
   let good=0n;for(const x of vals[0])for(const y of vals[1]){if((x|y)===BigInt(m))good++;brutePairs++;}
   const f=fourier(q,bs[0],bs[1],a,b);
   ck(f.num*BigInt(vals[0].length)*BigInt(vals[1].length)===good*(1n<<BigInt(f.denPower)),"Fourier enumeration disagrees");
   fourierTests++;
 }
 const star=[];for(const sigma of [0,1]){
   const q=120,ones=(1n<<120n)-1n,f=fourier(q,[],[ones],0n,BigInt(sigma));
   ck(f.num===3n**120n+(sigma?-1n:1n),"120-star Fourier parity");
   star.push({sigma,num:f.num.toString(),denPower:f.denPower});
 }
 return {status:"PASS",scope:"Exact moment evaluator and local dual-code character sum; no global enumeration",targetMask:"0x"+target.toString(16),keptMask:"0x"+keep.toString(16),
   evaluations,zetaTransforms,directChecks,fourierTests,brutePairs,star};
}
const read=n=>JSON.parse(readFileSync(new URL(n,import.meta.url),"utf8"));
console.log(JSON.stringify(run(read("../shtuka-tensor-17/evidence.json"),read("../shtuka-tensor-15/evidence.json")),null,2));
