// SHTUKA-TENSOR-16: Node >=18; exact integer arithmetic only.
function run(){
 const ck=(b,m)=>{if(!b)throw Error(m)};
 const N=20,M=38760n,dim=262144;
 const pop=x=>{let n=0;while(x){x&=x-1;n++;}return n};
 const top=x=>x.toString(2).length-1;
 const fact=[1n];for(let i=1;i<=N;i++)fact.push(fact[i-1]*BigInt(i));
 const factorial=n=>{let a=1n;for(let i=2;i<=n;i++)a*=BigInt(i);return a};
 const choose=(n,k)=>{let a=1n;for(let i=1;i<=k;i++)a=a*(BigInt(n)-BigInt(i)+1n)/BigInt(i);return a};
 ck(choose(N,6)===M,"label count");
 const coords=[],tab=Array.from({length:15},()=>Array(7).fill(null));
 for(let i=0;i<=14;i++)for(let j=0;j<=6;j++)if((i+j)%2===0&&(i<14-i||i===14-i&&j<6-j)){
   const k=1n<<BigInt(coords.length);coords.push([i,j]);tab[i][j]=tab[14-i][6-j]=k;
 }
 tab[7][3]=0n;
 ck(coords.length===26,"count-pair space");
 const relation=[[0,2],[1,3],[2,0],[2,2],[2,6],[4,0],[4,2],[4,4],[4,6],[6,2],[6,6],[7,1]];
 const target=relation.reduce((s,[i,j])=>s^tab[i][j],0n);
 ck(target===0x343c5a2n,"parent relation");
 // Row functionals that are common to all label count maps, and extra
 // parity functionals for affine dependencies of their incidence words.
 const diagRows=[0,2,4,6,8].map(k=>coords.reduce((s,[i,j],l)=>s|(Math.min(i+j,20-i-j)===k?1n<<BigInt(l):0n),0n));
 const parityRows=[2,4,6,8,10].map(k=>coords.reduce((s,[i,j],l)=>s|(Math.min(i+j,20-i-j)===k&&((j&1)^(k===10?1:0))?1n<<BigInt(l):0n),0n));
 const par=a=>{let s=0;while(a){a&=a-1n;s^=1;}return s};
 const rankRows=xs=>{const p=new Map();for(let a of xs)while(a){const j=top(a),b=p.get(j);if(b===undefined){p.set(j,a);break;}a^=b;}return p.size};
 ck(rankRows([...diagRows,...parityRows])===10,"independent diagonal/parity functionals");
 const targetDiag=diagRows.map(r=>par(r&target)),targetParity=parityRows.map(r=>par(r&target));
 ck(targetParity.join(",")==="0,1,0,1,1"&&targetDiag.some(Boolean),"target diagonal and triangle inconsistency");
 const perm=xs=>xs.length?xs.flatMap((v,i)=>perm(xs.filter((_,j)=>i!==j)).map(r=>[v,...r])):[[]];
 const maps=Array.from({length:5},(_,q)=>perm(Array.from({length:q},(_,i)=>i)).map(p=>Array.from({length:1<<q},(_,i)=>p.reduce((n,v,j)=>n|(((i>>j)&1)<<v),0))));
 const key=(s,p)=>{const a=Array(s.length);for(let i=0;i<s.length;i++)a[p[i]]=s[i].toString(21);return a.join("");};
 const canonical=(s,q)=>{let best=null;for(const p of maps[q]){const k=key(s,p);if(best===null||k<best)best=k;}return best;};
 const decode=k=>[...k].map(c=>parseInt(c,21));
 const shapes=[null,[canonical([14,6],1)]];
 // Inductively split occupied cells when adding a six-subset. Canonical
 // permutation of the membership bits identifies unlabelled families.
 for(let q=1;q<4;q++){
   const seen=new Set();
   for(const k of shapes[q]){
     const s=decode(k),n=1<<q,z=Array(2*n).fill(0);
     const rec=(i,left)=>{
       if(i===n){
         if(left)return;
         for(let b=0;b<q;b++)if(z.reduce((a,c,k)=>a+((k&n)&&(k&(1<<b))?c:0),0)===6)return;
         seen.add(canonical(z,q+1));return;
       }
       for(let t=0;t<=Math.min(left,s[i]);t++){z[i]=s[i]-t;z[i|n]=t;rec(i+1,left-t);}
     };
     rec(0,6);
   }
   shapes[q+1]=[...seen].sort();
 }
 ck(shapes.slice(1).map(a=>a.length).join(",")==="1,6,73,2942","shape census");
 const byOrder=[],certs=[],intersectionMoments=[];
 const denominatorPower=89,denominator=1n<<89n;
 let allProfiles=0,usedProfiles=0,pivotsTotal=0;
 for(let q=1;q<=4;q++){
   let families=0n,consistentFamilies=0n,moment=0n,profileTotal=0,examinedTotal=0,pivotTotal=0;
   const hist={},exceptional={},qcert=[];
   for(const k of shapes[q]){
     const s=decode(k),n=1<<q;
     ck(s.length===n&&s.reduce((a,b)=>a+b,0)===N,"cell census");
     for(let i=0;i<q;i++){
       ck(s.reduce((a,b,j)=>a+((j&(1<<i))?b:0),0)===6,"six-set size");
       for(let j=0;j<i;j++)ck(s.reduce((a,b,k)=>a+(((k&(1<<i))&&(k&(1<<j)))?b:0),0)<6,"distinct sets");
     }
     const permuted=new Set(maps[q].map(p=>key(s,p)));
     const ord=fact[N]/s.reduce((a,c)=>a*fact[c],1n)*BigInt(permuted.size);
     ck(ord%factorial(q)===0n,"orbit count divisibility");
     const unordered=ord/factorial(q);
     families+=unordered;
     const occupied=s.map((c,i)=>c?i:-1).filter(i=>i>=0);
     const dependencies=[];
     for(let u=1;u<n;u++){
       const p=pop(u&occupied[0])%2;
       if(occupied.every(i=>pop(u&i)%2===p))dependencies.push({mask:u,constant:p,arity:pop(u)});
     }
     ck(dependencies.length<=1&&dependencies.every(d=>d.arity===3&&d.constant===0||d.arity===4),"affine incidence classification");
     const dep=dependencies[0],kind=!dep?"generic":dep.arity===3?"triangle":dep.constant?"xor_all":"xor_empty";
     // Equality of the five diagonal coordinates across blocks gives
     // 5+21q as the universal upper bound. A triangle contributes four
     // more independent parity constraints; a four-set xor contributes five.
     const upper=5+21*q-(kind==="triangle"?4:kind==="generic"?0:5);
     const expectedConsistent=kind!=="triangle";
     const strides=[];let total=1;
     for(const c of s){strides.push(total);total*=c+1;}
     const totalEven=(total+(s.every(c=>c%2===0)?1:0))/2;
     ck(Number.isInteger(totalEven)&&total<=2**20,"profile index capacity");
     const cells=s.map((c,i)=>({c,i})).filter(a=>a.c>0).sort((a,b)=>a.c-b.c||a.i-b.i);
     const vals=Array(q).fill(0),P=new Map(),witness=[];
     let examined=0;
     const reduce=a=>{while(a){const j=top(a),b=P.get(j);if(b===undefined)return a;a^=b;}return 0n;};
     const rec=(i,sum,index)=>{
       if(P.size===upper)return;
       if(i===cells.length){
         if(sum%2)return;
         let a=0n;
         for(let j=0;j<q;j++){const v=tab[sum-vals[j]][vals[j]];ck(v!==null,"allowed even count");a|=v<<BigInt(26*j);}
         examined++;const b=reduce(a);
         if(b){P.set(top(b),b);witness.push(index);}
         return;
       }
       const {c,i:id}=cells[i];
       for(let k=0;k<=c;k++){
         for(let j=0;j<q;j++)if(id&(1<<j))vals[j]+=k;
         rec(i+1,sum+k,index+k*strides[id]);
         for(let j=0;j<q;j++)if(id&(1<<j))vals[j]-=k;
         if(P.size===upper)break;
       }
     };
     rec(0,0,0);
     ck(P.size===upper&&witness.length===upper,"rank upper attained for "+q+"/"+k);
     let repeated=0n;for(let j=0;j<q;j++)repeated|=target<<BigInt(26*j);
     const consistent=reduce(repeated)===0n;
     ck(consistent===expectedConsistent,"affine consistency "+q+"/"+k);
     if(consistent){consistentFamilies+=unordered;moment+=unordered<<BigInt(denominatorPower-upper);}
     const hkey=kind+"/"+upper+"/"+consistent;
     const h=hist[hkey]??={orbits:0,families:0n,rank:upper,consistent,kind};
     h.orbits++;h.families+=unordered;
     if(dep)exceptional[kind]=(exceptional[kind]||0n)+unordered;
     profileTotal+=totalEven;examinedTotal+=examined;pivotTotal+=witness.length;
     // Each profile index uses four base36 digits (36^4 > 2^20).
     qcert.push({key:k,rank:upper,consistent,kind,dependency:dep??null,families:unordered.toString(),orbitSize:permuted.size,totalEven,examined,
       pivots:witness.map(i=>i.toString(36).padStart(4,"0")).join("")});
   }
   ck(families===choose(M,q),"complete unordered coverage at q="+q);
   allProfiles+=profileTotal;usedProfiles+=examinedTotal;pivotsTotal+=pivotTotal;
   byOrder.push({order:q,orbits:shapes[q].length,families:families.toString(),consistentFamilies:consistentFamilies.toString(),
     histogram:Object.values(hist).sort((a,b)=>a.kind.localeCompare(b.kind)).map(h=>({...h,families:h.families.toString()})),
     totalEvenProfiles:profileTotal,examinedProfiles:examinedTotal,independentColumns:pivotTotal,
     momentNumeratorOver2pow89:moment.toString()});
   certs.push(qcert);intersectionMoments.push(moment);
 }
 // Independent combinatorial checks of exceptional family counts.
 const triangle=M*choose(6,3)*choose(14,3)/6n;
 const triangle4=triangle*(M-3n);
 const tripleXorCounts={6:0n,14:0n};
 for(const rec of certs[2]){
   const s=decode(rec.key),xorSize=s.reduce((a,c,i)=>a+(pop(i)%2?c:0),0);
   if(xorSize===6||xorSize===14)tripleXorCounts[xorSize]+=6n*BigInt(rec.families);
 }
 for(const k of [6,14])ck(tripleXorCounts[k]%24n===0n,"four-set completion count");
 const xorEmpty=tripleXorCounts[6]/24n,xorAll=tripleXorCounts[14]/24n;
 const get=(q,kind)=>BigInt(byOrder[q-1].histogram.find(h=>h.kind===kind)?.families??0);
 ck(get(3,"triangle")===triangle&&get(4,"triangle")===triangle4&&get(4,"xor_empty")===xorEmpty&&get(4,"xor_all")===xorAll,"independent exceptional counts");
 const [S1,S2,S3,S4]=intersectionMoments;
 const epsLower=S1-S2+S3-S4,epsUpper=S1-S2+S3;
 const fullBaseline=31n*(1n<<84n);
 const fullLower=fullBaseline-epsUpper,fullUpper=fullBaseline-epsLower;
 ck(epsLower>0n&&fullLower>0n&&fullUpper<denominator&&fullUpper-fullLower===S4,"bounds");
 const decimal=(a,b,k=24)=>{const scale=10n**BigInt(k),v=a*scale/b;return (v/scale).toString()+"."+(v%scale).toString().padStart(k,"0");};
 const summary={status:"PASS",N,twist:"O",labelCount:M.toString(),sectionDimension:dim,countPairDimension:26,
    diagonalRank:5,target:"0x"+target.toString(16),coordinates:coords,
    diagonalRows:diagRows.map(a=>"0x"+a.toString(16)),parityRows:parityRows.map(a=>"0x"+a.toString(16)),targetDiagonal:targetDiag,targetParity,
    orderSummaries:byOrder,exceptionalCounts:{triangle:triangle.toString(),quadContainsTriangle:triangle4.toString(),quadXorEmpty:xorEmpty.toString(),quadXorAll:xorAll.toString()},
    totalOrbitTypes:shapes.slice(1).reduce((n,a)=>n+a.length,0),totalEvenProfiles:allProfiles,examinedProfiles:usedProfiles,independentColumns:pivotsTotal,
    bonferroni:{denominatorPower,denominator:denominator.toString(),moments:intersectionMoments.map(a=>a.toString()),epsilonLower:epsLower.toString(),epsilonUpper:epsUpper.toString(),
      fullLower:fullLower.toString(),fullUpper:fullUpper.toString(),intervalWidth:S4.toString(),countMultiplierPower:dim-denominatorPower,
      decimalFloors:{epsilonLower:decimal(epsLower,denominator),epsilonUpper:decimal(epsUpper,denominator),fullLower:decimal(fullLower,denominator),fullUpper:decimal(fullUpper,denominator),
       fullLowerPercent:decimal(100n*fullLower,denominator),fullUpperPercent:decimal(100n*fullUpper,denominator),intervalWidth:decimal(S4,denominator),
       conditionalEpsilonLower:decimal(epsLower,denominator/32n),conditionalEpsilonUpper:decimal(epsUpper,denominator/32n)}}};
 // Chunk the witness index certificates below the GitHub contents API
 // single-file limit. All encodings are lossless and fully replayable.
 const chunks=[{orders:[1,2,3],cases:certs.slice(0,3).flatMap((cs,i)=>cs.map(c=>({order:i+1,...c})))}];
 const big=certs[3];for(let i=0;i<big.length;i+=500)chunks.push({orders:[4],cases:big.slice(i,i+500).map(c=>({order:4,...c}))});
 return {summary,chunks};
}
const result=run();
if(process.argv[2]==="--chunk"){
  const i=Number(process.argv[3]);
  if(!Number.isInteger(i)||!result.chunks[i])throw Error("invalid certificate chunk");
  console.log(JSON.stringify(result.chunks[i],null,2));
}else{
  console.log(JSON.stringify(result.summary,null,2));
}
