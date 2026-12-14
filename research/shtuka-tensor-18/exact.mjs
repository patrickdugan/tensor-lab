// SHTUKA-TENSOR-18: exact binary arithmetic, Node >=18.
function run(){
  const ck=(b,m)=>{if(!b)throw Error(m)};
  const n=20,b=6,limit=1<<n,pop=new Uint8Array(limit);
  for(let a=1;a<limit;a++)pop[a]=pop[a>>1]+(a&1);
  const choose=(n,k)=>{if(n<0||k<0||k>n)return 0;let v=1;for(let i=1;i<=k;i++)v=v*(n+1-i)/i;return v;};
  const cp=(n,k)=>Number(n>=0&&k>=0&&k<=n&&(n&k)===k);
  const isStd=a=>{let j=0;for(let i=0;i<n;i++)if(a>>i&1){j++;if(i+1<2*j)return false;}return true;};
  const std=Array.from({length:7},()=>[]),six=[];
  for(let a=0;a<limit;a++){if(pop[a]===6)six.push(a);if(pop[a]<=6&&isStd(a))std[pop[a]].push(a);}
  for(let s=0;s<=6;s++)ck(std[s].length===choose(n,s)-choose(n,s-1),"Bier basis census");
  ck(six.length===38760&&std.flat().length===six.length,"label basis");
  const top=a=>a.toString(2).length-1,hex=a=>"0x"+a.toString(16);
  const ins=(p,a)=>{while(a){const j=top(a),v=p.get(j);if(v===undefined){p.set(j,a);return true;}a^=v;}return false;};
  const parity=a=>{let p=0;while(a){a&=a-1n;p^=1;}return p;};
  const mom=k=>k===10?[[0,1],[1,3],[2,3,4,5]]:Array.from({length:Math.min(k,b)+1},(_,l)=>[l]);
  const cutoff=k=>k===10?5:Math.min(k,b);
  const degreeMask=(k,s,ls)=>{
    const d=cutoff(k),coef=[];
    for(let h=0;h<=Math.min(s,d);h++){
      let a=0;
      for(const l of ls)for(let j=0;j<=h;j++)if(cp(h,j))for(let r=0;r<=l;r++)
        a^=cp(j,r)*cp(k-j,l-r)*cp(n-s-l+r,b-s-l+r);
      coef.push(a);
    }
    return coef.reduce((a,v,h)=>a|(v<<h),0);
  };
  const ks=[0,2,4,6,8,10],tables={};
  let coefficientChecks=0,directAggregateTerms=0;
  for(const k of ks){
    tables[k]=Array.from({length:7},(_,s)=>mom(k).map(ls=>degreeMask(k,s,ls)));
    // Independently sum over the actual six-subsets containing S for
    // every realizable overlap j.  This does not use the coefficient formula.
    for(let s=0;s<=6;s++){
      const S=(1<<s)-1,bs=six.filter(B=>(B&S)===S);
      for(let j=0;j<=Math.min(s,k);j++){
        ck(k-j<=n-s,"overlap feasible");
        const A=((1<<j)-1)|(((1<<(k-j))-1)<<s);
        const aggregate=Array(mom(k).length).fill(0);
        for(const B of bs){
          const t=pop[A&B];
          for(const [i,ls] of mom(k).entries())for(const l of ls)aggregate[i]^=cp(t,l);
          directAggregateTerms++;
        }
        for(const [i,mask] of tables[k][s].entries()){
          let v=0;for(let h=0;h<=Math.min(s,cutoff(k));h++)if(mask>>h&1)v^=cp(j,h);
          ck(v===aggregate[i],"direct aggregate disagrees with Newton coefficients");
          coefficientChecks++;
        }
      }
    }
  }
  const expected4=[[0,0,0,0,0],[0,0,0,0,3],[0,0,0,2,5],[0,0,6,0,6],[0,2,4,2,4],[1,0,6,0,24],[1,2,4,8,16]];
  const expected8=[[0,0,0,0,0,0,0],[0,0,0,0,2,0,2],[0,0,0,2,4,2,4],[0,0,6,0,6,0,0],[0,2,4,2,4,0,0],[1,0,6,0,24,0,32],[1,2,4,8,16,32,64]];
  ck(JSON.stringify(tables[4])===JSON.stringify(expected4)&&JSON.stringify(tables[8])===JSON.stringify(expected8),"shared residual block");
  const basis34=[...std[3],...std[4]],idx34=new Int32Array(limit).fill(-1);
  basis34.forEach((a,i)=>idx34[a]=i);
  const d34=basis34.length;
  ck(d34===4655,"residual dimension");
  function residualCol(S,kind){
    const mask=kind===0?24:kind===1?8:16;
    ck((kind===0&&pop[S]===5||kind!==0&&pop[S]===6)&&isStd(S),"residual source");
    let v=0n;for(let T=S;;T=(T-1)&S){
      if(idx34[T]>=0&&(mask>>pop[T]&1))v|=1n<<BigInt(idx34[T]);
      if(!T)break;
    }return v;
  }
  const rpiv=new Map(),residualLower=[],residualByKind=[];
  for(const [kind,ss] of [[1,std[6]],[2,std[6]],[0,std[5]]]){
    const prev=rpiv.size;
    for(const S of ss)if(ins(rpiv,residualCol(S,kind)))residualLower.push([kind,S]);
    residualByKind.push({kind,generators:ss.length,added:rpiv.size-prev});
  }
  ck(rpiv.size===4467,"residual lower rank");
  const npiv=new Map(),residualNull=[];
  function nullVector(U,kind){
    let a=0n;
    for(let i=0;i<d34;i++){
      const T=basis34[i];
      if((T&U)===U&&(kind===0||kind===1&&pop[T]===3||kind===2&&pop[T]===4))a|=1n<<BigInt(i);
    }
    return a;
  }
  const nullCandidates=[[0,std[2]],[1,std[1]],[2,std[1]]],nullByKind=[];
  let nullConstraintChecks=0,lowerNullDotChecks=0;
  for(const [kind,us] of nullCandidates){
    const prev=npiv.size;
    for(const U of us){
      const a=nullVector(U,kind);
      // All actual columns vanish against this vector by subset counting.
      // The parity formula counts the intermediate subsets, including
      // the case U not contained in S.
      for(const [colKind,ss] of [[1,std[6]],[2,std[6]],[0,std[5]]])for(const S of ss){
        let val=0;
        if((S&U)===U){
          const allowed=colKind===0?[3,4]:colKind===1?[3]:[4];
          for(const h of allowed)if(kind===0||kind===1&&h===3||kind===2&&h===4)val^=cp(pop[S]-pop[U],h-pop[U]);
        }
        ck(val===0,"upper null identity");nullConstraintChecks++;
      }
      if(ins(npiv,a))residualNull.push([kind,U]);
    }
    nullByKind.push({kind,candidates:us.length,added:npiv.size-prev});
  }
  ck(npiv.size===188&&rpiv.size+npiv.size===d34,"matching upper nullspace");
  for(const [kind,U] of residualNull){
    const v=nullVector(U,kind);
    for(const [l,S] of residualLower){
      ck(!parity(v&residualCol(S,l)),"actual lower/null dot product");
      lowerNullDotChecks++;
    }
  }
  // Global rank in the complement-invariant middle stratum. Work on
  // the full 10-slice; restricting to one representative per complement
  // pair is injective on these symmetric row functions.
  const basis10=std.slice(0,6).flat(),idx10=new Int32Array(limit).fill(-1);
  basis10.forEach((a,i)=>idx10[a]=i);ck(basis10.length===15504,"full middle degree basis");
  const mpiv=new Map(),middleLower=[],middleRankIncrements=[];
  let middleColumns=0,middleNonzero=0;
  for(let s=0;s<=6;s++){
    const prev=mpiv.size;
    for(const S of std[s]){
      const v=Array(s+1).fill(0n);
      for(let T=S;;T=(T-1)&S){if(idx10[T]>=0)v[pop[T]]|=1n<<BigInt(idx10[T]);if(!T)break;}
      for(const [i,m] of tables[10][s].entries()){
        let a=0n;for(let h=0;h<=s;h++)if(m>>h&1)a^=v[h];
        middleColumns++;if(a)middleNonzero++;
        if(ins(mpiv,a))middleLower.push([i,S]);
      }
    }
    middleRankIncrements.push(mpiv.size-prev);
  }
  ck(mpiv.size===choose(19,5)&&middleLower.length===11628,"middle lower attains representative slice upper");
  // Full block elimination also checks the structural decomposition for
  // k=4 and 8, independently of the residual-block arithmetic.
  let allColumns=0;
  const fullRanks=[];
  for(const k of ks){
    const d=cutoff(k),basis=std.slice(0,d+1).flat(),idx=new Int32Array(limit).fill(-1);
    basis.forEach((S,i)=>idx[S]=i);
    const p=new Map(),inc=[];
    for(let s=0;s<=6;s++){
      const prev=p.size;
      for(const S of std[s]){
        const v=Array(s+1).fill(0n);
        for(let T=S;;T=(T-1)&S){if(idx[T]>=0)v[pop[T]]|=1n<<BigInt(idx[T]);if(!T)break;}
        for(const m of tables[k][s]){
          let a=0n;for(let h=0;h<=s;h++)if(m>>h&1)a^=v[h];ins(p,a);allColumns++;
        }
      }inc.push(p.size-prev);
    }
    const raw=k===10?choose(19,9):choose(20,k),sample=k===10?choose(19,5):choose(20,d);
    const expected=k===4||k===8?sample-188:sample;
    ck(p.size===expected,"global block rank");
    fullRanks.push({k,raw,sample,bierRows:basis.length,rank:p.size,defect:sample-p.size,
      degreePivots:Array.from({length:d+1},(_,h)=>[...p.keys()].filter(j=>pop[basis[j]]===h).length),rankIncrements:inc});
  }
  const d=fullRanks.reduce((s,r)=>s+r.raw,0),sample=fullRanks.reduce((s,r)=>s+r.sample,0),rank=fullRanks.reduce((s,r)=>s+r.rank,0);
  ck(d===262144&&sample===94184&&rank===93808,"global rank total");
  const summary={status:"PASS",scope:"N=20,O global joint exceptional count map; exact rank in arbitrary-field Bier bases",
    n,b,standardCounts:std.map(a=>a.length),coefficientMasks:tables,coefficientChecks,directAggregateTerms,
    residual:{dimension:d34,rank:rpiv.size,nullity:npiv.size,byKind:residualByKind,nullByKind,nullConstraintChecks,lowerNullDotChecks},
    middle:{fullDegreeDimension:basis10.length,rank:mpiv.size,upper:choose(19,5),columns:middleColumns,nonzero:middleNonzero,rankIncrements:middleRankIncrements},
    fullRanks,allColumns,rawDimension:d,previousSample:sample,exactGlobalRank:rank,additionalReduction:sample-rank,kernelDimension:d-rank,
    diagonalFiberEffectiveDimension:rank-5,oldFactorPower:d-sample,newFactorPower:d-rank};
  return {summary,certificates:{encoding:"20-bit subset masks; residual lower kind 0=mixed on five-set,1=triple on six-set,2=quad on six-set; upper kind 0=pair on both levels,1=singleton on triples,2=singleton on quads; middle index 0,1,2 for h1,h3,h5",residualLower,residualNull,middleLower}};
}
const r=run(),mode=process.argv[2]??"--summary";
if(!["--summary","--certificates"].includes(mode))throw Error("invalid mode");
console.log(JSON.stringify(mode==="--certificates"?r.certificates:r.summary,null,2));
