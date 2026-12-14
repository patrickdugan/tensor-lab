// SHTUKA-TENSOR-19: exact arithmetic, Node >=18.
import {readFileSync} from 'node:fs';
function run(parent,bonf){
 const ck=(b,m)=>{if(!b)throw Error(m)},n=20,lim=1<<20;
 const pop=new Uint8Array(lim);for(let a=1;a<lim;a++)pop[a]=pop[a>>1]+(a&1);
 const std=Array.from({length:7},()=>[]),labels=[];
 function rec(s,start,w){std[s].push(w);if(s<6)for(let i=Math.max(start,2*s+1);i<n;i++)rec(s+1,i+1,w|(1<<i));}
 rec(0,0,0);for(const a of std)a.sort((x,y)=>x-y);
 for(let a=0;a<lim;a++)if(pop[a]===6)labels.push(a);
 const C=Array.from({length:21},()=>Array(21).fill(0));
 C[0][0]=1;for(let i=1;i<=20;i++)for(let j=0;j<=i;j++)C[i][j]=C[i-1][j]^(j?C[i-1][j-1]:0);
 const cp=(a,b)=>a<0||b<0||b>a?0:C[a][b];
 const choose=(n,k)=>{if(k<0||k>n)return 0n;let c=1n;for(let j=1;j<=k;j++)c=c*BigInt(n+1-j)/BigInt(j);return c};
 const low=a=>(a&-a).toString(2).length-1,top=a=>a.toString(2).length-1;
 const insert=(p,a,reverse=false)=>{let f=reverse?low:top;while(a){const j=f(a),v=p.get(j);if(v===undefined){p.set(j,a);return true;}a^=v;}return false};
 const contains=(p,a,reverse=false)=>{let f=reverse?low:top;while(a){const v=p.get(f(a));if(v===undefined)return false;a^=v;}return true};
 const tables={};let coefficientChecks=0;
 for(const k of [6,8]){
   tables[k]=Array.from({length:7},(_,s)=>Array.from({length:7},(_,l)=>{
     const c=[];
     for(let j=0;j<=s;j++){let v=0;for(let r=0;r<=l;r++)v^=cp(j,r)*cp(k-j,l-r)*cp(20-s-l+r,6-s-l+r);
       for(let i=0;i<j;i++)v^=c[i]*cp(j,i);c.push(v);coefficientChecks++;
     }return c.reduce((r,x,i)=>r|(x<<i),0);
   }));
   ck(JSON.stringify(tables[k])===JSON.stringify(parent.coefficientMasks[k]),"parent coefficients");
 }
 const basis=std.flat(),idx=new Int32Array(lim).fill(-1);basis.forEach((s,i)=>idx[s]=i);
 ck(basis.length===labels.length&&labels.length===38760,"label basis");
 function col(S,m){let a=0n;for(let T=S;;T=(T-1)&S){if(m>>pop[T]&1)a|=1n<<BigInt(idx[T]);if(!T)break}return a}
 const prefix={},dual={};let transformed=0,prefixStarChecks=0;
 for(const k of [6,8]){
   const p=new Map(),ranks=[];
   for(let l=0;l<6;l++){
     for(let s=0;s<=6;s++){const m=tables[k][s][l];if(!m)continue;for(const S of std[s]){
       if(m&32){ck(m===32&&s===6&&pop[S]===6,"only top-five boundary columns");prefixStarChecks++}
       insert(p,col(S,m));transformed++;
     }}
     ranks.push(p.size);
   }
   prefix[k]={ranks,rank:p.size};
   dual[k]=p;
 }
 ck(prefix[6].rank===12427&&prefix[8].rank===12409,"prefix ranks");
 // Independently construct degree-five chain boundary and contraction.
 const boundRanks=[],levelMaps=[];let contractionChecks=0,boundarySquares=0;
 const face=(S,r)=>{let a=0n;for(let i=0;i<n;i++)if(S>>i&1)a|=1n<<BigInt(levelMaps[r].get(S^(1<<i)));return a};
 for(let r=0;r<=6;r++)levelMaps.push(new Map(std[r].map((s,i)=>[s,i])));
 for(let r=1;r<=6;r++){
   const p=new Map();for(const S of std[r])insert(p,face(S,r-1),true);
   boundRanks.push(p.size);
 }
 for(let r=0;r<=5;r++)for(const S of std[r]){
   // h adds site 20 if absent. This checks the augmented contracting homotopy on basis chains.
   const h=s=>(s&(1<<19))?[]:[s|(1<<19)];
   const d=s=>{const a=[];for(let i=0;i<n;i++)if(s>>i&1)a.push(s^(1<<i));return a};
   const set=new Set(),toggle=s=>set.has(s)?set.delete(s):set.add(s);
   for(const T of h(S))for(const U of d(T))toggle(U);
   for(const T of d(S))for(const U of h(T))toggle(U);
   ck(set.size===1&&set.has(S),"chain contraction");contractionChecks++;
   if(r>=2){const a=new Set();for(const T of d(S))for(const U of d(T))a.has(U)?a.delete(U):a.add(U);ck(!a.size,"boundary square");boundarySquares++;}
 }
 ck(boundRanks.join(",")==="1,18,152,798,2907,7752","boundary ranks");
 const r34=new Map();
 for(const S of std[6]){insert(r34,col(S,8));insert(r34,col(S,16))}
 for(const S of std[5])insert(r34,col(S,24));
 ck(r34.size===4467,"shared residual rank");
 const rExtra=new Map(r34);for(const S of std[4])insert(rExtra,col(S,8));ck(rExtra.size===4485,"extra triple boundary");
 const h5=new Map();for(const S of std[6])insert(h5,col(S,32));ck(h5.size===7752,"top-five rank");
 // Verify analytic direct-sum description of the prefix row spans.
 const make=(res,all4)=>{const p=new Map();for(let s=0;s<=(all4?4:2);s++)for(const S of std[s])insert(p,1n<<BigInt(idx[S]));
  if(res)for(const v of res.values())insert(p,v);
  for(const v of h5.values())insert(p,v);return p};
 const d6=make(rExtra,false),lower8=make(r34,false),d8=make(null,true);
 let inclusionChecks=0;
 for(const [a,p] of [[d6,dual[6]],[lower8,dual[8]]]){
   ck(a.size===p.size,"prefix decomposition dimensions");
   for(const v of a.values()){ck(contains(p,v),"decomposition inclusion");inclusionChecks++}
   for(const v of p.values()){ck(contains(a,v),"reverse inclusion");inclusionChecks++}
 }
 const raising=Array.from({length:7},(_,s)=>cp(8-s,6-s));
 ck(raising.join(",")==="0,1,1,0,0,1,1","six-to-eight raising diagonal");
 // Preimage of lower8 under this raising map is exactly d8: kernel
 // levels 0,3,4, image levels 1,2,5,6.  Check on a basis and rank.
 function raise(v){let z=0n;for(let s=0;s<=6;s++)if(raising[s]){
   const start=idx[std[s][0]],width=std[s].length,mask=((1n<<BigInt(width))-1n)<<BigInt(start);z|=v&mask;
 }return z}
 let raisedChecks=0;for(const v of d8.values()){ck(contains(lower8,raise(v)),"dual preimage witness");raisedChecks++}
 const high6=parent.fullRanks.find(r=>r.k===6).rank-prefix[6].rank;
 const high8=parent.fullRanks.find(r=>r.k===8).rank-prefix[8].rank;
 ck(d6.size===labels.length-high6&&d8.size===labels.length-high8,"dual dimensions");
 for(const v of d6.values()){ck(contains(d8,v),"dual code nesting");inclusionChecks++}
 // Every degree-five indicator is excluded (permutation invariance
 // extends from the single chosen standard five-set to all stars).
 const star5=std[5][0],starBit=1n<<BigInt(idx[star5]);
 ck(!contains(d6,starBit)&&!contains(d8,starBit),"minimum stars excluded");
 // A direct upper code word of weight 84, in both dual codes.
 const S6=std[6][0],boundary=col(S6,32);
 ck(contains(d6,boundary)&&contains(d8,boundary),"common explicit dual word");
 const boundarySupport=labels.filter(B=>cp(pop[B&S6],5));
 ck(boundarySupport.length===84,"dual word support");
 // 4-star shortening: product with any degree-one function on the
 // two-slice of the 16 remaining sites.  Use site 1's coefficient 0.
 const U=(1<<16)|(1<<17)|(1<<18)|(1<<19),starLabels=labels.filter(B=>(B&U)===U),uBit=1n<<BigInt(idx[U]);
 ck(starLabels.length===120&&idx[U]>=0&&contains(d8,uBit)&&!contains(d6,uBit),"star4 constant shortening");
 const d5p=new Map(),starBasis=[];
 for(let i=1;i<16;i++){
   const T=U|(1<<i);ck(idx[T]>=0,"standard five extension");starBasis.push(T);
   // Boundary coordinate (U minus its last vertex) union i occurs uniquely.
   ck(contains(h5,1n<<BigInt(idx[T]))===false,"individual star extension excluded");
   insert(d5p,face(T,4),true);
 }
 ck(d5p.size===15,"star4 top-five boundaries independent");
 // Check all 16 generators as actual functions on the 120-label star,
 // independent of the standard coordinates.
 const starP=new Map();for(const T of [U,...starBasis]){
   let v=0n;starLabels.forEach((B,i)=>{if((B&T)===T)v|=1n<<BigInt(i)});insert(starP,v,true);
 }
 ck(starP.size===16,"star affine basis");
 // Direct enumerate small parity-conditioned allowed-pair counts.
 const starSmall=[];let parityCountChecks=0;
 for(let q=1;q<=9;q++){
   const sums=[0n,0n];for(let y=0;y<1<<q;y++)sums[pop[y]%2]+=1n<<BigInt(pop[y]);
   for(let s=0;s<2;s++){ck(2n*sums[s]===3n**BigInt(q)+((s+q)%2?-1n:1n),"parity enumerator");parityCountChecks++}
   starSmall.push({q,counts:sums.map(String)});
 }
 // Certified approximation bound when replacing the two conditionally
 // uniform high codes with independent pairs.  The first 15 moments
 // agree.  Use S4 from the fully audited parent moment census.
 const N=38760,den15=4n**15n;
 let best={k:0,num:0n,den:1n},cross=null;
 for(let k=16;k<=N;k++){
   const b=choose(k,15),num=b<den15?b:den15,den=den15*choose(k,4);
   if(num*best.den>best.num*den)best={k,num,den};
   if(b>=den15&&cross===null)cross=k;
 }
 ck(best.k===33&&cross===34,"exact maximum");
 const S4=BigInt(bonf.bonferroni.moments[3]),baseDen=1n<<89n,errNum=best.num*256n*S4,errDen=best.den*baseDen;
 const decimal=(a,b,d=28)=>{const z=10n**BigInt(d),q=a*z/b;return (q/z).toString()+"."+(q%z).toString().padStart(d,"0")};
 ck(errNum*10n**15n<919n*errDen,"error <9.19e-13");
 const high=high6+high8,lower=parent.exactGlobalRank-high;
 ck(high===52496&&lower===41312,"conditional dimensions");
 return {status:"PASS",scope:"N=20,O: conditional top-six moment codes",prefix,coefficientChecks,transformed,prefixStarChecks,
  chain:{ranks:boundRanks,contractionChecks,boundarySquares},residual:{rank:r34.size,extendedRank:rExtra.size,top5Rank:h5.size},
  dual:{D6:d6.size,D8:d8.size,raising,high6,high8,lowerDimension:lower,conditionalLowerDimension:lower-5,
    nestingDifference:d8.size-d6.size,minimumDistanceLower:16,commonWordUpper:84,star5:star5,wordSupport:boundarySupport},
  checks:{inclusionChecks,raisedChecks,parityCountChecks},star4:{fixedMask:U,labels:starLabels.length,affineDimension:starP.size,top5BoundaryRank:d5p.size,
    dualShorteningD6:0,dualShorteningD8:1,starSmall,parityProbNumerators:[(3n**120n+1n).toString(),(3n**120n-1n).toString()],denominatorPower:240},
  approximation:{maximizer:best.k,firstSaturation:cross,maxRatioNumerator:best.num.toString(),maxRatioDenominator:best.den.toString(),S4Numerator:S4.toString(),
   errorNumerator:errNum.toString(),errorDenominator:errDen.toString(),errorFloor:decimal(errNum,errDen),
   conditionalTailBoundNumerator:(32n*256n*S4).toString(),conditionalTailBoundDenominator:(baseDen*choose(16,4)).toString()},
  rank:parent.exactGlobalRank,highDimension:high,lowerDimension:lower};
}
const read=name=>JSON.parse(readFileSync(new URL(name,import.meta.url),"utf8"));
console.log(JSON.stringify(run(read("../shtuka-tensor-18/evidence.json"),read("../shtuka-tensor-16/evidence.json")),null,2));
