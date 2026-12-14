// SHTUKA-TENSOR-17, exact Node >=18.
function run(){
 const ck=(b,m)=>{if(!b)throw Error(m)};
 const choose=(n,k)=>{if(k<0||k>n)return 0;let a=1;for(let j=1;j<=k;j++)a=a*(n-j+1)/j;return a};
 const pop=new Uint8Array(1<<20);for(let i=1;i<pop.length;i++)pop[i]=pop[i>>1]+(i&1);
 const bit=(a,i)=>Boolean(a>>BigInt(i)&1n),top=a=>a.toString(2).length-1,low=a=>(a&-a).toString(2).length-1;
 const insert=(p,a,reverse=false)=>{const idx=reverse?low:top;while(a){const k=idx(a),b=p.get(k);if(b===undefined){p.set(k,a);return true;}a^=b;}return false;};
 const contains=(p,a,reverse=false)=>{const idx=reverse?low:top;while(a){const b=p.get(idx(a));if(b===undefined)return false;a^=b;}return true;};
 const allMemo=new Map(),testMemo=new Map();
 function all(n,k){
   if(k<0||k>n)return [];
   const key=n+","+k;if(allMemo.has(key))return allMemo.get(key);
   let a;if(k===0)a=[0];else if(k===n)a=[(1<<n)-1];else a=[...all(n-1,k),...all(n-1,k-1).map(w=>w|(1<<(n-1)))];
   allMemo.set(key,a);return a;
 }
 function test(n,k,d){
   ck(d>=0&&d<=k&&k+d<=n,"slice parameter");
   const key=[n,k,d].join(",");if(testMemo.has(key))return testMemo.get(key);
   let a;if(d===0)a=[(1<<k)-1];else if(n===k+d)a=all(n,k);
   else a=[...test(n-1,k,d),...test(n-1,k-1,d-1).map(w=>w|(1<<(n-1)))];
   ck(a.length===choose(n,d),"sample cardinality");testMemo.set(key,a);return a;
 }
 function standard(mask,n){
   let j=0;for(let i=0;i<n;i++)if(mask&(1<<i)){j++;if(i+1<2*j)return false;}return true;
 }
 let smallSystems=0,smallEntries=0,smallRankRows=0;
 for(let n=1;n<=11;n++)for(let k=0;k<=n;k++)for(let d=0;d<=Math.min(k,n-k);d++){
   const samples=test(n,k,d),basis=Array.from({length:d+1},(_,j)=>all(n,j).filter(a=>standard(a,n))).flat();
   ck(basis.length===samples.length&&new Set(samples).size===samples.length,"small slice census");
   const piv=new Map();
   for(const a of samples){
     let row=0n;for(let j=0;j<basis.length;j++)if((a&basis[j])===basis[j])row|=1n<<BigInt(j);
     ck(insert(piv,row,true),"Bier sample interpolation rank");
     smallRankRows++;smallEntries+=basis.length;
   }
   smallSystems++;
 }
 const ks=[0,2,4,6,8,10],degrees=k=>k===10?[1,3,5]:Array.from({length:Math.min(6,k)+1},(_,i)=>i);
 const bm=(j,l)=>Number(l<=j&&(j&l)===l);
 const mid=j=>[1^bm(j,1),bm(j,1)^bm(j,3),bm(j,2)^bm(j,3)^bm(j,4)^bm(j,5)];
 const moments=(k,j)=>k===10?mid(j):degrees(k).map(l=>bm(j,l));
 let transformChecks=0;
 for(const k of ks){
   const js=Array.from({length:k===10?3:Math.min(k,6)+1},(_,i)=>i),p=new Map();
   for(const j of js){const v=moments(k,j).reduce((a,b,i)=>a|(BigInt(b)<<BigInt(i)),0n);ck(insert(p,v),"moment transform invertible");transformChecks++;}
   if(k===10)for(let j=0;j<=6;j++){ck(JSON.stringify(mid(j))===JSON.stringify(mid(6-j)),"middle complement invariance");transformChecks++;}
 }
 ck(mid(3).every(x=>x===0),"middle fixed count zero");
 const source=[[0,2],[1,3],[2,0],[2,2],[2,6],[4,0],[4,2],[4,4],[4,6],[6,2],[6,6],[7,1]];
 const target=Object.fromEntries(ks.map(k=>[k,Array(degrees(k).length).fill(0)]));
 for(let [i,j] of source){
   if(i+j>10){i=14-i;j=6-j;}
   const k=i+j;
   if(k===10&&j>3)j=6-j;
   for(const [l,b] of moments(k,j).entries())target[k][l]^=b;
 }
 const blocks=ks.map(k=>{
   const raw=k===10?all(19,9).map(a=>a|(1<<19)):all(20,k);
   const samples=k===10?test(19,9,5).map(a=>a|(1<<19)):test(20,k,Math.min(k,6));
   const rawSet=new Set(raw);
   ck(samples.every(a=>rawSet.has(a))&&new Set(samples).size===samples.length,"universal sample subset");
   return {k,raw,samples};
 });
 const total=blocks.reduce((a,b)=>a+b.raw.length,0),compressed=blocks.reduce((a,b)=>a+b.samples.length,0);
 ck(total===262144&&compressed===94184,"dimension compression");
 const packedSamples=blocks.map(b=>({k:b.k,masks:b.samples.map(a=>a.toString(16).padStart(5,"0")).join("")}));
 const familyColumn=(k,counts)=>{
   const q=counts.length;let a=0n;
   for(let u=0;u<q;u++)for(const [i,b] of moments(k,counts[u]).entries())if(b)a|=1n<<BigInt(i*q+u);
   return a;
 };
 const targetVec=(k,q)=>target[k].reduce((a,b,i)=>a|(b?((1n<<BigInt(q))-1n)<<BigInt(i*q):0n),0n);
 function projectFamily(k,words,labels){
   const p=new Map(),seen=new Set();
   for(const a of words){
     const counts=labels.map(b=>pop[a&b]),key=counts.join("");
     if(seen.has(key))continue;seen.add(key);
     insert(p,familyColumn(k,counts),true);
   }
   return {p,profiles:seen.size,rank:p.size,consistent:contains(p,targetVec(k,labels.length),true)};
 }
 function fromCells(s,q){
   const labels=Array(q).fill(0);let pos=0;
   for(let i=0;i<s.length;i++)for(let j=0;j<s[i];j++,pos++)for(let l=0;l<q;l++)if(i&(1<<l))labels[l]|=1<<pos;
   ck(pos===20&&labels.every(x=>pop[x]===6)&&new Set(labels).size===q,"incidence family");return labels;
 }
 const families=[];
 for(let c=0;c<6;c++)families.push({name:"pair-intersection-"+c,labels:fromCells([8+c,6-c,6-c,c],2)});
 families.push({name:"generic-triple",labels:fromCells([2,6,6,0,6,0,0,0],3)});
 families.push({name:"xor-triangle",labels:fromCells([11,0,0,3,0,3,3,0],3)});
 families.push({name:"generic-four",labels:all(20,6).filter((_,i)=>[0,1423,9871,32345].includes(i))});
 for(const [name,key] of [["four-xor-empty","8000033003300000"],["four-xor-all","0440400260000000"],["four-triangle","5003033060000000"]]){
   families.push({name,labels:fromCells([...key].map(c=>parseInt(c,21)),4)});
 }
 const universe=all(20,6);let seed=0x93c2da1f;
 const next=()=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return seed>>>0;};
 for(const q of [5,6,8,12,16]){
   const s=new Set();while(s.size<q)s.add(universe[next()%universe.length]);
   families.push({name:"irregular-"+q,labels:[...s]});
 }
 let familyBlocks=0,familyRowChecks=0;
 const irregular=families.map(({name,labels})=>{
   const q=labels.length;
   ck(labels.length===new Set(labels).size&&labels.every(a=>pop[a]===6),"family valid");
   const results=blocks.map(b=>{
     const raw=projectFamily(b.k,b.raw,labels),sample=projectFamily(b.k,b.samples,labels);
     ck(raw.rank===sample.rank&&raw.consistent===sample.consistent,"sample exact "+name+"/"+b.k);
     for(const x of raw.p.values()){ck(contains(sample.p,x,true),"full rank space equality");familyRowChecks++;}
     familyBlocks++;
     return {k:b.k,rank:sample.rank,consistent:sample.consistent,rawProfiles:raw.profiles,sampleProfiles:sample.profiles};
   });
   const relation=[];if(q<=4)for(let u=1;u<1<<q;u++){
     let z=0;for(let i=0;i<q;i++)if(u>>i&1)z^=labels[i];
     if(z===0||z===(1<<20)-1)relation.push({mask:u,constant:z!==0?1:0,arity:pop[u]});
   }
   return {name,labels:labels.map(a=>"0x"+a.toString(16)),relations:relation,rank:results.reduce((a,b)=>a+b.rank,0),consistent:results.every(b=>b.consistent),blocks:results};
 });
 const cube=[],cubeCertificates=[];
 let profileChecks=0,polyCoefficientChecks=0,cubeIndependentColumns=0,cubeSampleChecks=0;
 for(let t=0;t<=6;t++){
   const q=1<<t,maskPair=(1<<(2*t))-1,coreMask=((1<<(6-t))-1)<<(2*t);
   const labels=Array.from({length:q},(_,u)=>{let a=coreMask;for(let i=0;i<t;i++)a|=1<<(2*i+((u>>i)&1));return a;});
   ck(labels.every(a=>pop[a]===6)&&new Set(labels).size===q,"cube labels");
   const profileColumn=(k,pm,c)=>{
     let a=0,b=0;for(let i=0;i<t;i++){if(pm>>(2*i)&1)a|=1<<i;if(pm>>(2*i+1)&1)b|=1<<i;}
     const counts=Array.from({length:q},(_,u)=>c+pop[a&~u]+pop[b&u]);
     return familyColumn(k,counts);
   };
   const sub=[];
   for(const block of blocks){
     const k=block.k,ds=degrees(k),bound=ds.reduce((a,l)=>a+Array.from({length:Math.min(l,t)+1},(_,j)=>choose(t,j)).reduce((x,y)=>x+y,0),0);
     const piv=new Map(),witness=[];
     let examined=0;
     for(let pm=0;pm<1<<(2*t);pm++)for(let c=0;c<=6-t;c++){
       const rem=k-pop[pm]-c;if(rem<0||rem>14-t)continue;
       const col=profileColumn(k,pm,c);
       for(let j=0;j<ds.length;j++){
         const v=Array.from({length:q},(_,u)=>Number(bit(col,j*q+u)));
         for(let i=0;i<t;i++)for(let u=0;u<q;u++)if(u&(1<<i))v[u]^=v[u^(1<<i)];
         for(let u=0;u<q;u++)if(pop[u]>ds[j]){ck(v[u]===0,"moment polynomial degree");polyCoefficientChecks++;}
       }
       if(insert(piv,col))witness.push([pm,c]);examined++;profileChecks++;
     }
     ck(piv.size===bound&&contains(piv,targetVec(k,q)),"full product RM image");
     const samp=new Map(),seen=new Set();
     for(const a of block.samples){
       const pm=a&maskPair,c=pop[a&coreMask],idx=pm*8+c;
       if(seen.has(idx))continue;seen.add(idx);insert(samp,profileColumn(k,pm,c),true);
     }
     ck(samp.size===piv.size,"cube universal sample rank");
     for(const col of piv.values()){ck(contains(samp,col,true),"cube sample row space");cubeSampleChecks++;}
     const vp=new Map();for(const [pm,c] of witness){ck(insert(vp,profileColumn(k,pm,c),true),"cube witness independent");cubeIndependentColumns++;}
     ck(vp.size===bound&&contains(vp,targetVec(k,q),true),"cube witness target");
     sub.push({k,rank:bound,columns:examined,sampleProfiles:seen.size,degrees:ds});
     cubeCertificates.push({t,k,witness});
   }
   const rank=sub.reduce((a,b)=>a+b.rank,0),affineBound=16*q+5*(t+1)+5;
   ck(rank<=affineBound,"affine upper comparison");
   cube.push({t,labels:q,rank,affineOnlyBound:affineBound,extraDeficiency:affineBound-rank,consistent:true,blocks:sub});
 }
 const mult=[5,5,4,4,3,3,2],union=[];
 let cubeSubsetCount=0;
 for(let t=0;t<=4;t++){
   const q=1<<t,denPower=cube[t].rank,full=1<<q;
   const row=Array.from({length:7},(_,l)=>Array.from({length:q},(_,u)=>{
     let a=0n;for(let j=0;j<q;j++)if(pop[j]<=l&&(j&u)===j)a|=1n<<BigInt(j);return a;
   }));
   const rank=(mask,l)=>{const p=new Map();for(let u=0;u<q;u++)if(mask>>u&1)insert(p,row[l][u],true);return p.size;};
   let result=0n;const hist={};
   for(let mask=1;mask<full;mask++){
     const size=pop[mask];let r=0;
     for(let l=0;l<=6;l++){const z=l>=t?size:rank(mask,l);r+=mult[l]*z;}
     ck(r<=denPower&&r>=26,"cube subfamily rank");
     const term=1n<<BigInt(denPower-r);
     result+=size%2?term:-term;
     const key=size+"/"+r;hist[key]=(hist[key]||0)+1;cubeSubsetCount++;
   }
   ck(result>0n&&result<=BigInt(q)*(1n<<BigInt(denPower-26)),"union bound");
   const den=1n<<BigInt(denPower);
   const dec=(a,b,k=30)=>{const z=10n**BigInt(k),n=a*z/b;return (n/z).toString()+"."+(n%z).toString().padStart(k,"0");};
   union.push({t,labels:q,subfamilies:full-1,denPower,numerator:result.toString(),fractionFloor:dec(result,den),conditionalFractionFloor:dec(result,den/32n),rankHistogram:hist});
 }
 return {summary:{status:"PASS",field:"F2",scope:"N20,O; all-order universal sample compression; complete cube-subfamily rank theorem with full cube t<=6 certificates",blockSizes:blocks.map(b=>({k:b.k,raw:b.raw.length,compressed:b.samples.length})),rawDimension:total,compressedVariables:compressed,uniformCountFactorPower:total-compressed,momentDegrees:ks.map(k=>({k,degrees:degrees(k)})),target,smallSystems,smallEntries,smallRankRows,transformChecks,irregular,familyBlocks,familyRowChecks,cube,profileChecks,polyCoefficientChecks,cubeIndependentColumns,cubeSampleChecks,union,cubeSubsetCount},packedSamples,cubeCertificates};
}
const r=run(),mode=process.argv[2]??"--summary";
if(!["--summary","--samples","--witnesses"].includes(mode))throw Error("expected --summary, --samples, or --witnesses");
console.log(JSON.stringify(mode==="--samples"?r.packedSamples:mode==="--witnesses"?r.cubeCertificates:r.summary,null,2));
