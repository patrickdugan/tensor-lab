// SHTUKA-TENSOR-07; Node >=18; no dependencies.
function run(){
  const ck=(ok,m)=>{if(!ok)throw Error(m)};
  const deg=p=>p===0n?-1:p.toString(2).length-1;
  const pm=(a,b)=>{let s=0n;while(b){if(b&1n)s^=a;b>>=1n;a<<=1n}return s};
  const qr=(a,b)=>{ck(b!==0n,"zero denominator");let q=0n,d=deg(b);while(a&&deg(a)>=d){const k=BigInt(deg(a)-d);q^=1n<<k;a^=b<<k}return [q,a]};
  const div=(a,b)=>{const [q,r]=qr(a,b);ck(r===0n,"not divisible");return q};
  const gcd=(a,b)=>{while(b)[a,b]=[b,qr(a,b)[1]];return a};
  const egcd=(a,b)=>{let s=1n,t=0n,u=0n,v=1n;while(b){const [q,r]=qr(a,b);[a,b]=[b,r];[s,u]=[u,s^pm(q,u)];[t,v]=[v,t^pm(q,v)]}return [a,s,t]};
  const R=(a,b=1n)=>{ck(b!==0n,"rational denominator");if(!a)return [0n,1n];let g=gcd(a,b);return [div(a,g),div(b,g)]};
  const z=R(0n),one=R(1n);
  const eq=(a,b)=>a[0]===b[0]&&a[1]===b[1];
  const add=(a,b)=>R(pm(a[0],b[1])^pm(b[0],a[1]),pm(a[1],b[1]));
  const mul=(a,b)=>R(pm(a[0],b[0]),pm(a[1],b[1]));
  const rh=a=>Math.max(deg(a[0]),deg(a[1]));
  const enc=a=>a.map(x=>x.toString(16)).join("/");
  const ph=a=>Math.max(...a.map(deg));
  const primitive=a=>a.reduce(gcd,0n)===1n;
  const plus=(a,b)=>a.map((v,j)=>v^b[j]);
  const dot=(a,b)=>a.reduce((s,v,j)=>s^pm(v,b[j]),0n);
  const lead=a=>a.reduce((s,v,j)=>s|(deg(v)===ph(a)?1<<j:0),0);
  const cross=(a,b)=>[pm(a[1],b[2])^pm(a[2],b[1]),pm(a[0],b[2])^pm(a[2],b[0]),pm(a[0],b[1])^pm(a[1],b[0])];
  const eval1=(v,u)=>add(R(v[0]),mul(R(v[1]),u));
  const nz=a=>a[0]!==0n;
  const nonsing=(v,u,vv)=>nz(eval1(v,u))&&nz(eval1(v,vv));
  let basisChecks=0,reductionSteps=0,oracleCalls=0,oracleRows=0,oracleUnknowns=0,oracleBasisVectors=0,oracleZeroLabels=0,oracleEmpty=0,upperCoordinates=0,upperLabels=0;
  const solve=(u,v)=>{
    ck(nz(u)&&nz(v)&&!eq(u,v),"distinct nonzero inputs");
    const w=add(u,v),c=mul(u,v);
    let rel=[pm(w[0],c[1]),pm(c[0],w[1]),pm(w[1],c[1])];
    const g0=rel.reduce(gcd,0n);rel=rel.map(p=>div(p,g0));
    const [p,q,r]=rel,[g,s,t]=egcd(p,q);
    ck((pm(s,p)^pm(t,q))===g&&gcd(g,r)===1n,"Bezout");
    let A=[div(q,g),div(p,g),0n], B=[pm(r,s),pm(r,t),g];
    ck(dot(rel,A)===0n&&dot(rel,B)===0n,"initial kernel");
    ck(cross(A,B).every((x,j)=>x===rel[j]),"primitive cross product");
    let steps=0;
    while(lead(A)===lead(B)){
      if(ph(A)>ph(B))[A,B]=[B,A];
      const k=ph(B)-ph(A),before=ph(B);B=plus(B,A.map(p=>p<<BigInt(k)));
      ck(ph(B)<before,"degree reduction must descend");steps++;
    }
    if(ph(A)>ph(B))[A,B]=[B,A];
    const d1=ph(A),d2=ph(B);
    ck(d1>=0&&d2>=d1&&lead(A)!==lead(B),"reduced basis");
    ck(dot(rel,A)===0n&&dot(rel,B)===0n,"reduced kernel");
    ck(cross(A,B).every((x,j)=>x===rel[j]),"basis cross product");
    ck(d1+d2===ph(rel),"degree sum");
    const s1=nonsing(A,u,v),s2=nonsing(B,u,v);
    const best=s1?A:s2?B:plus(A,B),d=s1?d1:d2;
    ck(ph(best)===d&&primitive(best)&&nonsing(best,u,v),"attaining primitive witness");
    ck(eq(add(mul(w,R(best[0])),mul(c,R(best[1]))),R(best[2])),"rational witness relation");
    ck(d<=rh(w),"unweighted complement upper");
    basisChecks++;reductionSteps+=steps;
    return {u,v,w,c,rel,A,B,d1,d2,best,d,singular_low:!s1&&d1<d2,low_nonsingular:s1,steps};
  };
  // Independent polynomial coefficient nullspace in raw ambient coordinates.
  const kernel=(rel,N,h)=>{
    const n=3**N,stride=h+1,maxR=ph(rel),cols=n*stride,rows=[];
    for(let axis=0;axis<N;axis++){
      const step=3**axis;
      for(let pos=0;pos<n;pos++)if(Math.floor(pos/step)%3===0){
        for(let k=0;k<=h+maxR;k++){
          let row=0n;
          for(let d=0;d<3;d++)for(let j=0;j<=h;j++){
            const e=k-j;if(e>=0&&((rel[d]>>BigInt(e))&1n))row|=1n<<BigInt((pos+d*step)*stride+j);
          }
          if(row)rows.push(row);
        }
      }
    }
    const piv=new Map();
    for(let a of rows){
      while(a){const p=deg(a),b=piv.get(p);if(b===undefined){piv.set(p,a);break}a^=b;}
    }
    const ps=[...piv.keys()].sort((a,b)=>a-b),out=[];
    for(let i=0;i<cols;i++)if(!piv.has(i)){
      let v=1n<<BigInt(i);
      for(const p of ps){let a=piv.get(p)&v,par=0;while(a){a&=a-1n;par^=1}if(par)v|=1n<<BigInt(p);}
      out.push(v);
    }
    // Independently verify every emitted basis vector satisfies every row.
    for(const v of out)for(const r of rows){let a=v&r,par=0;while(a){a&=a-1n;par^=1}ck(par===0,"nullspace verification");}
    oracleCalls++;oracleRows+=rows.length;oracleUnknowns+=cols;oracleBasisVectors+=out.length;
    return {out,n,stride,dimension:out.length};
  };
  const extract=(bits,i,stride)=>(bits>>BigInt(i*stride))&((1n<<BigInt(stride))-1n);
  const evalN=(bits,stride,N,label,u,v)=>{
    let value=z;
    for(let T=0;T<(1<<N);T++){
      let i=0,prod=one;
      for(let j=0;j<N;j++)if(T&(1<<j)){i+=3**j;prod=mul(prod,label&(1<<j)?v:u)}
      const a=extract(bits,i,stride);if(a)value=add(value,mul(R(a),prod));
    }
    return value;
  };
  const lowerOracle=(s,N)=>{
    const h=N*s.d-1;if(h<0)return {below:h,dimension:0,reason:"nonnegative height"};
    const K=kernel(s.rel,N,h);
    if(!K.dimension){oracleEmpty++;return {below:h,dimension:0,reason:"empty polynomial kernel"}}
    let label=-1;
    for(let i=0;i<(1<<N);i++)if(K.out.every(b=>!nz(evalN(b,K.stride,N,i,s.u,s.v)))){label=i;break}
    ck(label>=0,"below-optimum kernel has no forced zero label");
    oracleZeroLabels++;return {below:h,dimension:K.dimension,reason:"forced zero diagonal weight",label};
  };
  const upper=(s,N)=>{
    let T=[1n];for(let j=0;j<N;j++)T=T.flatMap(a=>s.best.map(b=>pm(a,b)));
    ck(ph(T)===N*s.d&&primitive(T),"tensor witness height");
    for(let axis=0;axis<N;axis++){
      const step=3**axis;
      for(let pos=0;pos<T.length;pos++)if(Math.floor(pos/step)%3===0)ck(dot(s.rel,[T[pos],T[pos+step],T[pos+2*step]])===0n,"tensor axis relation");
    }
    const stride=N*s.d+1,bits=T.reduce((s,a,i)=>s|(a<<BigInt(stride*i)),0n);
    for(let label=0;label<(1<<N);label++){
      let a=one;for(let j=0;j<N;j++)a=mul(a,eval1(s.best,label&(1<<j)?s.v:s.u));
      const b=evalN(bits,stride,N,label,s.u,s.v);
      ck(nz(b)&&eq(a,b),"all tensor weights nonzero");upperLabels++;
    }
    upperCoordinates+=T.length;return {height:ph(T),coordinates:T.length,nonzero_weights:1<<N};
  };
  // Independent exhaustive first-row search for low heights.
  let brutePairs=0,bruteCandidates=0;
  const brute=s=>{
    ck(s.d<=5,"brute cap");
    for(let h=0;h<=s.d;h++){
      let feasible=false;
      for(let a=0n;a<(1n<<BigInt(h+1));a++)for(let b=0n;b<(1n<<BigInt(h+1));b++){
        bruteCandidates++;
        if(!a&&!b)continue;
        const d=add(mul(s.w,R(a)),mul(s.c,R(b)));
        if(d[1]===1n&&deg(d[0])<=h&&nonsing([a,b,d[0]],s.u,s.v))feasible=true;
      }
      if(feasible){ck(h===s.d,"brute optimum");brutePairs++;return}
    }throw Error("brute no optimum");
  };
  const inputs=new Map();
  for(let a=1n;a<8n;a++)for(let b=1n;b<8n;b++){const r=R(a,b);inputs.set(enc(r),r)}
  const fs=[...inputs.values()],hist={};
  let pairs=0,singular=0,strictBetter=0,zero=0,relaxedGap=0;
  const cases=[];
  for(let i=0;i<fs.length;i++)for(let j=i+1;j<fs.length;j++){
    const s=solve(fs[i],fs[j]);lowerOracle(s,1);upper(s,1);brute(s);pairs++;
    if(s.singular_low)singular++;
    if(s.d<rh(s.w))strictBetter++;
    if(s.d===0)zero++;
    if(s.d>s.d1)relaxedGap++;
    const key=[s.d1,s.d2,s.d].join(",");hist[key]=(hist[key]||0)+1;
    cases.push(s);
  }
  const monomial=[];
  for(const [a,b] of [[1,2],[1,3],[1,4],[1,7],[1,12],[2,4],[2,5],[2,6],[2,7],[2,10],[3,9],[3,12]]){
    const s=solve(R(1n<<BigInt(a)),R(1n<<BigInt(b)));
    ck(s.d===b-a&&s.d1===Math.min(2*a,b-a),"monomial formula");
    const powers=[];
    for(const N of [1,2,3]){const l=lowerOracle(s,N),h=upper(s,N);powers.push({N,...h,lower:l});}
    monomial.push({a,b,h_w:rh(s.w),degrees:[s.d1,s.d2],optimum:s.d,singular_low:s.singular_low,powers});
  }
  const zs=solve(R(2n),R(2n,3n));ck(zs.d===0&&rh(zs.w)===2,"constant complement");
  for(const N of [2,3,4])upper(zs,N);
  const picks=[],seen=new Set();
  for(const s of cases){const key=[s.d1,s.d2,s.d,s.singular_low].join(",");if(!seen.has(key)){seen.add(key);picks.push(s)}}
  const powerCases=[];
  for(const s of picks)for(const N of [2,3]){
    powerCases.push({u:enc(s.u),v:enc(s.v),degrees:[s.d1,s.d2],optimum:s.d,N,lower:lowerOracle(s,N),upper:upper(s,N)});
  }
  return {status:"PASS",field:"F2(t)",rational_inputs:fs.length,unordered_pairs:pairs,degree_histogram:hist,unique_low_singular:singular,strict_improvement_over_unweighted:strictBetter,zero_optimum:zero,relaxed_height_gap:relaxedGap,basis_checks:basisChecks,reduction_steps:reductionSteps,brute_pairs:brutePairs,brute_candidates:bruteCandidates,raw_kernel_calls:oracleCalls,raw_kernel_rows:oracleRows,raw_kernel_unknowns:oracleUnknowns,raw_kernel_basis_vectors:oracleBasisVectors,empty_kernel_certificates:oracleEmpty,forced_zero_label_certificates:oracleZeroLabels,upper_tensor_coordinates:upperCoordinates,upper_nonzero_labels:upperLabels,constant_example:{u:enc(zs.u),v:enc(zs.v),h_w:rh(zs.w),optimum:zs.d},monomial,powerCases};
}
console.log(JSON.stringify(run(),null,2));
