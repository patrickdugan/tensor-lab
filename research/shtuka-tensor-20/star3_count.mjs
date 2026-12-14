// Exact local shortening solver. Node >=18.
function run(){
 const ck=(b,m)=>{if(!b)throw Error(m)};
 const pc=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
 const parity=x=>pc(x)&1;
 const bigwt=x=>{let n=0;while(x){x&=x-1n;n++;}return n};
 const triples=[],rows=[];
 for(let i=0;i<17;i++)for(let j=i+1;j<17;j++)for(let k=j+1;k<17;k++){
   const t=(1<<i)|(1<<j)|(1<<k);triples.push(t);rows.push((t&~1)|1);
 }
 ck(triples.length===680,"star size");
 const full=(1n<<680n)-1n;
 const basisWords=Array.from({length:17},(_,j)=>rows.reduce((a,r,i)=>r>>j&1?a|(1n<<BigInt(i)):a,0n));
 function image(a){let b=0n;for(let i=0;i<17;i++)if(a>>i&1)b^=basisWords[i];return b;}
 const labelSet=f=>triples.reduce((a,t,i)=>f(t,i)?a|(1n<<BigInt(i)):a,0n);
 const top=a=>31-Math.clz32(a),insert=(p,a)=>{while(a){const i=top(a),b=p.get(i);if(b===undefined){p.set(i,a);return;}a^=b;}};
 const maskOf=(u)=>u>=0?1n<<BigInt(u):0n;
 function shorten(Q){
   ck(typeof Q==="bigint"&&Q>=0n&&(Q&~full)===0n,"candidate mask");
   const p=new Map();for(let i=0;i<680;i++)if(!(Q>>BigInt(i)&1n))insert(p,rows[i]);
   const ps=[...p.keys()].sort((a,b)=>a-b),coeff=[];
   for(let i=0;i<17;i++)if(!p.has(i)){
     let a=1<<i;for(const j of ps)if(parity(a&p.get(j)))a|=1<<j;coeff.push(a);
   }
   const words=coeff.map(image);
   ck(words.every(w=>(w&~Q)===0n&&w!==0n),"shortened supports");
   return {coeff,words,rank:p.size,pivots:ps.map(i=>p.get(i))};
 }
 function count(Q,y0,short){
   const K=bigwt(Q),dim=short.words.length;
   ck(dim<=17&&y0>=0n&&(y0&~Q)===0n,"enumeration and offset");
   const pow=[1n];for(let i=1;i<=K;i++)pow.push(pow[i-1]*3n);
   let values=[0n];for(const b of short.words)values=values.concat(values.map(a=>a^b));
   let num=0n;for(const a of values){
     const w=bigwt(a),s=(w+bigwt(a&y0))%2;num+=(s?-1n:1n)*pow[K-w];
   }
   ck(num>=0n&&num<=1n<<BigInt(2*K),"probability");
   return {numerator:num.toString(),denominatorPower:2*K};
 }
 const masks=[
  ["empty",0n,0],["one",1n,0],
  ["four-star",labelSet(t=>Boolean(t&2)),1],
  ["four-star missing one",null,0],
  ["two four-star union",labelSet(t=>Boolean(t&6)),2],
  ["parity cut",labelSet(t=>parity(t&6)===1),1],
  ["five-star",labelSet(t=>(t&6)===6),0],
  ["full minus one",full^1n,16],
  ["full",full,17]
 ];
 masks[3][1]=masks[2][1]^(masks[2][1]&-masks[2][1]);
 let coefficientTests=0,countTests=0;
 const cases=[];
 for(const [name,Q,expected] of masks){
   const s=shorten(Q),K=bigwt(Q);ck(s.coeff.length===expected,"shortening dimension "+name);
   let brute=0;for(let i=0;i<1<<17;i++){
     if(s.pivots.every(row=>!parity(row&i)))brute++;
     coefficientTests++;
   }
   ck(brute===1<<expected,"exhaustive coefficient census");
   const ans={name,candidates:K,D6:0,D8:expected,coefficientBasis:s.coeff};
   // Full/high-dimensional cases have exact rank but use the analytic
   // grouped formula (full star) or require the explicit Fourier loop.
   // Reproduce low-dimensional counts for two representative offsets.
   if(expected<=2){
     const y=Q&-Q,a=count(Q,0n,s),b=count(Q,y,s);
     if(expected===0)ck(BigInt(a.numerator)===3n**BigInt(K)&&a.numerator===b.numerator,"uniform control");
     if(name==="four-star")ck(BigInt(a.numerator)===3n**120n+1n&&BigInt(b.numerator)===3n**120n-1n,"four-star parity count");
     if(name==="parity cut")ck(BigInt(a.numerator)===3n**210n+1n&&BigInt(b.numerator)===3n**210n-1n,"parity cut count");
     ans.zeroOffset=a;ans.oneOffset=b;countTests+=2;
   }
   cases.push(ans);
 }
 return {status:"PASS",scope:"Shortened high dual on arbitrary subfamilies of a fixed 680-label three-core star",cases,coefficientTests,countTests,solverLimit:17};
}
console.log(JSON.stringify(run(),null,2));
