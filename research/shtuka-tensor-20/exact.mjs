// SHTUKA-TENSOR-20: exact integer finite certificates, Node >=18.
import {readFileSync} from 'node:fs';
function run(parent,bonf){
 const ck=(b,m)=>{if(!b)throw Error(m)};
 const choose=(n,k)=>{if(k<0||n<k)return 0n;let a=1n;for(let i=1;i<=k;i++)a=a*BigInt(n+1-i)/BigInt(i);return a};
 const D=14*13*12*11*10*9;
 function profile(cap,budget,strict){
   let checked=0,min=Infinity,equality=[],best=null;
   function rec(ds,c,left){
     if(ds.length===6){
       const e=ds.reduce((a,v)=>a+v,0),num=ds.reduce((a,v,i)=>a*Math.max(0,14-i-v),1);
       const gap=91*num-(budget-e)*D;checked++;
       if(gap<min){min=gap;best=ds.slice();}
       ck(strict?gap>0:gap>=0,"matching profile inequality");
       if(!gap)equality.push(ds.slice());
       return;
     }
     for(let z=0;z<=Math.min(c,left);z++)rec([...ds,z],z,left-z);
   }
   rec([],cap,budget);
   return {cap,budget,checked,minGap:min,minimizer:best,equality};
 }
 const first=profile(11,24,true),second=profile(8,29,false);
 ck(JSON.stringify(second.equality)==="[[8,8,8,0,0,0]]","unique equality profile");
 const starWeights=Array.from({length:6},(_,k)=>choose(20-k,6-k));
 ck(starWeights.slice(0,5).every(x=>x%2n===0n)&&starWeights[5]===15n,"code weight parity");
 // Independent finite rank checks for shortening on fixed cores.
 // Columns are actual coefficients of f in the standard-subset basis,
 // with the d5 boundary and pair annihilator constraints of studies 18-19.
 const pop=new Uint8Array(1<<20);for(let i=1;i<pop.length;i++)pop[i]=pop[i>>1]+(i&1);
 function std(n,d){
   const a=[];
   function rec(s,next,S){a.push(S);if(s===d)return;for(let i=Math.max(next,2*s+1);i<n;i++)rec(s+1,i+1,S|(1<<i));}
   rec(0,0,0);return a.sort((a,b)=>pop[a]-pop[b]||a-b);
 }
 const top=a=>a.toString(2).length-1,low=a=>(a&(-a)).toString(2).length-1;
 function ins(p,a,lo=false){let f=lo?low:top;while(a){let j=f(a),v=p.get(j);if(v===undefined){p.set(j,a);return true;}a^=v;}return false}
 const all=std(20,4),quad=all.filter(s=>pop[s]===4),pair=all.filter(s=>pop[s]===2);
 const qi=new Map(quad.map((s,i)=>[s,i])),pi=new Map(pair.map((s,i)=>[s,i]));
 ck(quad.length===3705&&pair.length===170,"standard basis levels");
 let boundaryColumns=0,pairEntries=0,independentChecks=0,uniqueTopFaces=0;
 const stars=[];
 for(let r=1;r<=5;r++){
   const n=20-r,U=((1<<r)-1)<<n,us=1<<19;
   const basis=std(n,5-r).map(s=>s|U);
   ck(basis.length===Number(choose(n,5-r)),"star degree-filtered dimension");
   const tops=new Set(),Q=new Map(),P=new Map(),combined=new Map(),P2=new Map();
   for(const S of basis){
     const k=pop[S];let a=0n,b=0n;
     if(k===5){
       for(let i=0;i<20;i++)if(S&(1<<i)){
         const j=qi.get(S^(1<<i));ck(j!==undefined,"standard face");a|=1n<<BigInt(j);boundaryColumns++;
       }
       const witness=S^us;ck(!tops.has(witness),"unique core-deleting face");tops.add(witness);uniqueTopFaces++;
     }
     if(k===3||k===4){
       for(let T=S;;T=(T-1)&S){
         if(pop[T]===2){const j=pi.get(T);ck(j!==undefined,"standard pair face");b|=1n<<BigInt(j);pairEntries++;}
         if(T===0)break;
       }
     }
     ins(Q,a);ins(P,b);ins(combined,a|(b<<BigInt(quad.length)),true);
     // Second constraint rank with reverse pair coordinate order.
     let v=0n;for(let j=0;j<pair.length;j++)if((b>>BigInt(j))&1n)v|=1n<<BigInt(pair.length-1-j);
     ins(P2,v,true);independentChecks++;
   }
   ck(Q.size===tops.size&&combined.size===Q.size+P.size&&P.size===P2.size,"rank split and independent pair elimination");
   stars.push({r,labels:Number(choose(n,6-r)),P5:basis.length,topBoundaryRank:Q.size,pairRank:P.size,D8:basis.length-Q.size,D6:basis.length-combined.size});
 }
 ck(stars.map(x=>x.D6).join(",")==="799,1,0,0,0"&&stars.map(x=>x.D8).join(",")==="969,153,17,1,0","shortening table");
 const vertices=Array.from({length:18},(_,i)=>i+1),inc=new Map();
 for(const S of std(19,3))if(pop[S]===3){let z=0n;for(const [i,j] of vertices.entries())if(S&(1<<j))z|=1n<<BigInt(i);ins(inc,z);}
 ck(inc.size===18,"standard triple vertex incidence rank");
 // Actual star-three weight enumerator and Krawtchouk coefficients.
 const triples=[];for(let i=0;i<17;i++)for(let j=i+1;j<17;j++)for(let k=j+1;k<17;k++)triples.push((1<<i)|(1<<j)|(1<<k));
 ck(triples.length===680,"star-three labels");
 const aff=new Map();
 for(const T of triples)ins(aff,BigInt(1|((T>>1)<<1)));
 ck(aff.size===17,"affine syndrome map onto");
 const weights=[];
 let actualWeightChecks=0;
 for(let q=0;q<=16;q++){
   const m=((1<<q)-1)<<1;
   const expected=Number(choose(q,1)*choose(17-q,2)+choose(q,3));
   let actual=0;for(const T of triples){actual+=pop[T&m]&1;actualWeightChecks++;}
   ck(actual===expected,"direct weight formula");
   weights.push([actual,680-actual]);
 }
 const minWeight=Math.min(...weights.flat().filter(x=>x>0));ck(minWeight===120,"star-three minimum distance");
 const pow3=[1n];for(let i=1;i<=680;i++)pow3.push(pow3[i-1]*3n);
 const starSyndromes=[];let signedSubsetChecks=0,krawtchoukChecks=0,syndromeChecks=0;
 for(let h=0;h<=16;h++){
   const v=(1<<h)-1,actual=Array(17).fill(0);
   for(let J=0;J<1<<16;J++){actual[pop[J]]+=(pop[J&v]&1)?-1:1;signedSubsetChecks++;}
   const K=[];
   for(let q=0;q<=16;q++){
     let z=0n;for(let j=0;j<=q;j++){const w=choose(h,j)*choose(16-h,q-j);z+=(j&1)?-w:w;}
     ck(z===BigInt(actual[q]),"Krawtchouk independent sign census");K.push(z);krawtchoukChecks++;
   }
   for(let sigma=0;sigma<2;sigma++){
     let sum=0n,direct=0n;
     for(let c=0;c<=1;c++)for(let q=0;q<=16;q++){
       const w=weights[q][c],sign=((w+c*sigma)&1)?-1n:1n;
       sum+=sign*K[q]*pow3[680-w];
       direct+=sign*BigInt(actual[q])*pow3[680-w];
     }
     ck(sum===direct&&sum>0n&&sum<=1n<<1360n,"exact character sum");
     const dev=sum>=pow3[680]?sum-pow3[680]:pow3[680]-sum;
     ck(dev*pow3[120]<=(1n<<17n)-1n ? true : dev<=((1n<<17n)-1n)*pow3[560],"relative correction bound");
     starSyndromes.push({h,sigma,numerator:sum.toString()});syndromeChecks++;
   }
 }
 // The general 31-wise thinning bound, based on the parent fourth moment.
 const M=38760,r=31,four=4n**BigInt(r),S4=BigInt(bonf.bonferroni.moments[3]),den=1n<<89n;
 let best={k:0,num:0n,den:1n},saturation=0;
 for(let k=r+1;k<=M;k++){
   const c=choose(k,r);
   if(!saturation&&c>=four)saturation=k;
   const num=c<four?c:four,dd=four*choose(k,4);
   if(num*best.den>best.num*dd)best={k,num,den:dd};
 }
 ck(best.k===66&&saturation===66&&best.num*choose(66,4)===best.den,"exact envelope maximizer");
 const errorNum=256n*S4,errorDen=den*choose(66,4),tailNum=32n*256n*S4,tailDen=den*choose(32,4);
 ck(errorNum*10n**17n<5397n*errorDen&&tailNum*10n**14n<3462n*tailDen,"outward error and tail");
 const dec=(a,b,d=32)=>{const z=10n**BigInt(d),q=a*z/b;return (q/z).toString()+"."+(q%z).toString().padStart(d,"0")};
 ck(parent.dual.D6===12427&&parent.dual.D8===12597&&parent.dual.minimumDistanceLower===16&&parent.dual.commonWordUpper===84,"prior code receipt");
 return {status:"PASS",scope:"N20 O conditional high-code distance bounds and all fixed-core shortenings",matching:{injectionCount:D,firstGap:first,dualGap:second,starWeights:starWeights.map(String),P5NonstarLower:26,dualLower:32,dualUpper:84,independence:31},stars,star1:{vertexIncidenceRank:inc.size},checks:{boundaryColumns,pairEntries,independentChecks,uniqueTopFaces,actualWeightChecks,signedSubsetChecks,krawtchoukChecks,syndromeChecks},star3:{labels:680,syndromeRank:aff.size,weights,minWeight,denominatorPower:1360,syndromes:starSyndromes},approximation:{order:r,maximizer:best.k,saturation,cBefore:choose(saturation-1,r).toString(),cAt:choose(saturation,r).toString(),fourPower:four.toString(),maxRatioDenominator:choose(66,4).toString(),S4Numerator:S4.toString(),errorNumerator:errorNum.toString(),errorDenominator:errorDen.toString(),errorFloor:dec(errorNum,errorDen),conditionalTailNumerator:tailNum.toString(),conditionalTailDenominator:tailDen.toString(),conditionalTailFloor:dec(tailNum,tailDen)}};
}
const read=name=>JSON.parse(readFileSync(new URL(name,import.meta.url),"utf8"));
console.log(JSON.stringify(run(read("../shtuka-tensor-19/evidence.json"),read("../shtuka-tensor-16/evidence.json")),null,2));
