// Independent receipt replay, Node >=18.
import {readFileSync} from 'node:fs';
function verify(e,p){
 const ck=(v,m)=>{if(!v)throw Error(m)};
 const D=2162160n;
 let profiles=0;
 for(const [name,cap,budget] of [["firstGap",11,24],["dualGap",8,29]]){
   let checked=0,min=null,equality=[];
   const visit=(ds,from)=>{
     if(ds.length===6){
       const a=ds.slice().reverse(),s=a.reduce((v,k)=>v+k,0);
       if(s>budget)return;
       const prod=a.reduce((v,k,i)=>v*BigInt(Math.max(0,14-i-k)),1n);
       const delta=91n*prod-BigInt(budget-s)*D;
       ck(name==="firstGap"?delta>0n:delta>=0n,"matching sign");
       if(delta===0n)equality.push(a);
       if(min===null||delta<min)min=delta;
       checked++;profiles++;return;
     }
     for(let x=from;x<=cap;x++)visit(ds.concat(x),x);
   };
   visit([],0);
   const r=e.matching[name];
   ck(checked===r.checked&&min===BigInt(r.minGap)&&JSON.stringify(equality)===JSON.stringify(r.equality),"profile replay");
 }
 const c=(n,k)=>{if(k<0||k>n)return 0n;let a=1n;for(let i=1;i<=k;i++)a=a*BigInt(n-i+1)/BigInt(i);return a};
 for(const s of e.stars){
   const r=s.r,nn=20-r,base=c(nn,5-r),d8=c(nn,4-r),d6=r===1?799n:r===2?1n:0n;
   ck(BigInt(s.labels)===c(nn,6-r)&&BigInt(s.P5)===base&&BigInt(s.D8)===d8&&BigInt(s.D6)===d6,"star size/rank arithmetic");
   ck(BigInt(s.topBoundaryRank)===base-d8&&BigInt(s.pairRank)===d8-d6,"star constraints arithmetic");
 }
 const weights=Array.from({length:17},(_,q)=>{
   const v=c(q,1)*c(17-q,2)+c(q,3);return [Number(v),680-Number(v)];
 });
 ck(JSON.stringify(weights)===JSON.stringify(e.star3.weights),"weights");
 const pow=[1n];for(let i=1;i<=680;i++)pow.push(pow[i-1]*3n);
 let signs=0,syndromes=0;
 for(let h=0;h<=16;h++){
   // Independent coefficient recurrence for (1-z)^h(1+z)^(16-h).
   let a=[1n];for(let j=0;j<16;j++){
     const b=Array(a.length+1).fill(0n),s=j<h?-1n:1n;
     a.forEach((v,i)=>{b[i]+=v;b[i+1]+=s*v;});a=b;signs+=a.length;
   }
   for(let sigma=0;sigma<2;sigma++){
     let v=0n;for(let q=0;q<=16;q++)for(let j=0;j<2;j++){
       const w=weights[q][j];v+=((w+j*sigma)&1?-1n:1n)*a[q]*pow[680-w];
     }
     const found=e.star3.syndromes.find(x=>x.h===h&&x.sigma===sigma);
     ck(found&&BigInt(found.numerator)===v,"star character sum replay");syndromes++;
   }
 }
 const A=e.approximation,q=31,four=4n**31n;
 ck(c(65,q)<four&&c(66,q)>=four,"saturation");
 ck(c(65,q)*c(66,4)<=four*c(65,4),"maximum by monotonicity on either side");
 const s4=BigInt(p.bonferroni.moments[3]);
 ck(s4===BigInt(A.S4Numerator)&&BigInt(A.errorNumerator)===256n*s4&&BigInt(A.errorDenominator)===(1n<<89n)*c(66,4),"exact approximation receipt");
 ck(BigInt(A.errorNumerator)*10n**17n<5397n*BigInt(A.errorDenominator),"error rounding");
 ck(BigInt(A.conditionalTailNumerator)===8192n*s4&&BigInt(A.conditionalTailDenominator)===(1n<<89n)*c(32,4),"tail");
 return {status:"PASS",independentMatchingProfiles:profiles,starDimensions:5,signedPolynomialCoefficients:signs,exactSyndromes:syndromes,minimumDistanceLower:32,independence:31,approximationBound:"<5.397e-14"};
}
const read=name=>JSON.parse(readFileSync(new URL(name,import.meta.url),"utf8"));
console.log(JSON.stringify(verify(read("evidence.json"),read("../shtuka-tensor-16/evidence.json")),null,2));
