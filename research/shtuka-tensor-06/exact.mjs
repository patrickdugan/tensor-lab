// SHTUKA-TENSOR-06; Node >=18, no dependencies.
function run(){
  const ck=(ok,msg)=>{if(!ok)throw Error(msg)};
  const deg=a=>a===0n?-1:a.toString(2).length-1;
  const pm=(a,b)=>{let s=0n;while(b){if(b&1n)s^=a;b>>=1n;a<<=1n}return s};
  const qr=(a,b)=>{ck(b!==0n,"zero denominator");let q=0n,d=deg(b);while(a&&deg(a)>=d){const k=BigInt(deg(a)-d);q^=1n<<k;a^=b<<k}return [q,a]};
  const gcd=(a,b)=>{while(b)[a,b]=[b,qr(a,b)[1]];return a};
  const R=(a,b=1n)=>{ck(b!==0n,"zero rational denominator");if(!a)return [0n,1n];let g=gcd(a,b);return [qr(a,g)[0],qr(b,g)[0]]};
  const z=R(0n),o=R(1n),x0=R(2n);
  const re=(a,b)=>a[0]===b[0]&&a[1]===b[1];
  const ra=(a,b)=>R(pm(a[0],b[1])^pm(b[0],a[1]),pm(a[1],b[1]));
  const rm=(a,b)=>R(pm(a[0],b[0]),pm(a[1],b[1]));
  const ri=a=>R(a[1],a[0]);
  // E=F2(x)[y], y^2=y+x^3; exact reduced rational polynomials.
  const Q=(a,b=z)=>[a,b],zero=Q(z),one=Q(o),x=Q(x0),y=Q(z,o),yp=Q(o,o),w=Q(ri(x0));
  const eq=(a,b)=>re(a[0],b[0])&&re(a[1],b[1]);
  const iz=a=>eq(a,zero);
  const add=(a,b)=>Q(ra(a[0],b[0]),ra(a[1],b[1]));
  const x3=R(8n);
  const mul=(a,b)=>{
    if(iz(a)||iz(b))return zero;
    if(eq(a,one))return b;if(eq(b,one))return a;
    const c=rm(a[1],b[1]);
    return Q(ra(rm(a[0],b[0]),rm(c,x3)),ra(ra(rm(a[0],b[1]),rm(a[1],b[0])),c));
  };
  const inv=a=>{const c=Q(ra(a[0],a[1]),a[1]),n=mul(a,c);ck(re(n[1],z)&&!re(n[0],z),"nonzero norm");return Q(rm(c[0],ri(n[0])),rm(c[1],ri(n[0])))};
  const pow=(a,n)=>{if(n<0)return pow(inv(a),-n);let b=one;while(n){if(n%2)b=mul(b,a);a=mul(a,a);n=Math.floor(n/2)}return b};
  const u=mul(y,w),v=mul(yp,w);
  ck(eq(add(u,v),w)&&eq(mul(u,v),x)&&eq(mul(mul(u,v),w),one),"field relations");
  const places=["P","Q","O"],H=256n,mask=(1n<<H)-1n;
  let series=0n;for(let j=3n;j<H;j*=2n)series|=1n<<j;
  ck(((series^pm(series,series)^8n)&mask)===0n,"series equation");
  const lead=a=>{ck(a!==0n,"unresolved valuation");let n=0;while(!(a&1n)){a>>=1n;n++}return n};
  const val=(a,p)=>{
    if(iz(a))return Infinity;
    const den=pm(a[0][1],a[1][1]),aa=pm(a[0][0],a[1][1]),bb=pm(a[1][0],a[0][1]);
    if(p==="O")return 2*deg(den)-Math.max(aa?2*deg(aa):-Infinity,bb?2*deg(bb)+3:-Infinity);
    ck(p==="P"||p==="Q","place");
    return lead((aa^pm(bb,series^(p==="Q"?1n:0n)))&mask)-lead(den);
  };
  ck(places.map(p=>val(w,p)).join(",")==="-1,-1,2","w divisor");
  const mat=(m,n,f)=>Array.from({length:m},(_,i)=>Array.from({length:n},(_,j)=>f(i,j)));
  const mm=(A,B)=>mat(A.length,B[0].length,(i,j)=>{let s=zero;for(let k=0;k<B.length;k++)if(!iz(A[i][k])&&!iz(B[k][j]))s=add(s,mul(A[i][k],B[k][j]));return s});
  const tr=A=>mat(A[0].length,A.length,(i,j)=>A[j][i]);
  const meq=(A,B)=>A.every((row,i)=>row.every((a,j)=>eq(a,B[i][j])));
  const eye=n=>mat(n,n,(i,j)=>i===j?one:zero);
  const kron=(A,B)=>mat(A.length*B.length,A[0].length*B[0].length,(i,j)=>mul(A[Math.floor(i/B.length)][Math.floor(j/B[0].length)],B[i%B.length][j%B[0].length]));
  const tp=(A,N)=>{let B=[[one]];for(let i=0;i<N;i++)B=kron(B,A);return B};
  const Z=[[one,one],[u,v]],Zi=[[mul(v,x),x],[mul(u,x),x]],M=[[one,zero],[w,one]],J=[[zero,one],[one,zero]];
  ck(meq(mm(Z,Zi),eye(2))&&meq(mm(Zi,Z),eye(2)),"one-copy inverse");
  const pop=a=>{let n=0;while(a){n+=a&1;a>>=1}return n};
  const content=(A,p)=>Math.min(...A.flat().map(a=>val(a,p)));
  const supported=a=>a.every(r=>(r[1]&(r[1]-1n))===0n);
  const height=A=>{
    ck(A.flat().every(supported),"unexpected denominator");
    // For all sampled invertible maps the determinant is a P,Q,O unit
    // outside the displayed places (proof in README), hence no other
    // place contributes to their content. 
    return -places.reduce((s,p)=>s+content(A,p),0);
  };
  const permMatrix=(Zn,p,lam)=>mat(Zn.length,Zn.length,(i,j)=>mul(Zn[i][p[j]],lam[j]));
  const weighted=(Zn,Zni,p,lam)=>mm(permMatrix(Zn,p,lam),Zni);
  let seed=0xc52c891d;
  const rnd=()=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return seed>>>0};
  const permutation=n=>{const p=Array.from({length:n},(_,j)=>j);for(let i=n-1;i>0;i--){const j=rnd()%(i+1);[p[i],p[j]]=[p[j],p[i]]}return p};
  const weights=n=>Array.from({length:n},()=>[x,y,yp].reduce((s,a)=>mul(s,pow(a,Number(rnd()%3)-1)),one));
  let maps=0,inductionChecks=0,zeroPlaceFormulaChecks=0,maximalSupportChecks=0,gramCases=0,gramEntries=0,witnessEntries=0,unitControls=0;
  const records=[];
  function complementCertificate(L,N){
    const n=L.length, a=L[0],mO=content(L,"O");
    let T=-1;
    for(let t=0;t<n;t++){
      let s=zero;
      for(let j=t;;j=(j-1)&t){
        s=add(s,mul(a[j],pow(w,pop(t)-2*pop(j))));
        if(j===0)break;
      }
      ck(eq(s,L[t][0]),"independent constant-coefficient formula");zeroPlaceFormulaChecks++;
    }
    for(let j=0;j<n;j++)if(!iz(a[j])){
      ck(val(a[j],"O")-mO>=2*pop(j),"zero-place coefficient bound");
      inductionChecks++;
      if(T<0||pop(j)>pop(T))T=j;
    }
    ck(T>=0,"nonzero first row");
    const S=(n-1)^T,k=pop(S);
    ck(eq(L[S][T],mul(a[T],pow(w,k))),"maximal-support row formula");
    maximalSupportChecks++;
    for(const p of ["P","Q"])ck(val(a[T],p)-content(L,p)>=k,"pole-place bound");
    const bound=2*pop(T)+2*k,h=height(L);
    ck(bound===2*N&&h>=bound,"weighted complement height lower bound");
    maps++;
    return {height:h,T_weight:pop(T),lower:bound};
  }
  for(let N=1;N<=4;N++){
    const n=1<<N,zn=tp(Z,N),zi=tp(Zi,N),jn=tp(J,N),mn=tp(M,N);
    const id=Array.from({length:n},(_,j)=>j),co=id.map(j=>(n-1)^j),ones=id.map(()=>one);
    ck(meq(mm(zn,zi),eye(n)),"tensor inverse");
    ck(meq(mm(mm(tr(zn),jn),zn),jn.map(row=>row.map(a=>mul(a,pow(w,N))))),"tensor Gram identity");
    gramEntries+=n*n;
    ck(meq(mm(mn,zn),permMatrix(zn,co,ones)),"unweighted swap");
    ck(height(mn)===2*N,"attained complement height");
    const base=complementCertificate(mn,N);
    ck(base.T_weight===0,"unweighted support");
    const weightedResults=[],paired=[];
    // Structured weights include partial support, plus three seeded sets. Every scalar is a
    // P,Q,O-supported unit, as are the basis determinant and its inverse.
    const all=[
      id.map(j=>pow(x,pop(j))),
      id.map(j=>pow(mul(y,inv(yp)),pop(j))),
      id.map(j=>mul(pow(y,pop(j)),pow(yp,N-pop(j)))),
      ...Array.from({length:N-1},(_,i)=>id.map(j=>pow(x,pop(j&((1<<(i+1))-1))))),
      ...Array.from({length:3},()=>weights(n))
    ];
    for(const [index,lam] of all.entries()){
      const L=weighted(zn,zi,co,lam);
      ck(meq(mm(L,zn),permMatrix(zn,co,lam)),"weighted complement witness");
      witnessEntries+=n*n;
      const cert=complementCertificate(L,N);
      if(index>=3&&index<3+N-1)ck(cert.T_weight===index-2,"intermediate maximal-support test");
      weightedResults.push(cert);
    }
    for(let j=0;j<4;j++){
      const p=j===0?id:j===1?co:permutation(n),pc=p.map(k=>(n-1)^k);
      const a=j===0?ones:weights(n),b=j===1?ones:weights(n);
      const L1=weighted(zn,zi,pc,a),L3=weighted(zn,zi,p,b);
      ck(meq(mm(L1,zn),permMatrix(zn,pc,a))&&meq(mm(L3,zn),permMatrix(zn,p,b)),"paired witness");
      witnessEntries+=2*n*n;
      // J_N L1^T J_N L3 is a weighted complement; compare an
      // independently constructed matrix, then check its height certificate.
      const L=mm(mm(mm(jn,tr(L1)),jn),L3),c=a.map((a,i)=>mul(a,b[i]));
      ck(meq(L,weighted(zn,zi,co,c)),"arbitrary-permutation Gram reduction");
      gramEntries+=n*n;gramCases++;
      const r=complementCertificate(L,N),h1=height(L1),h3=height(L3);
      ck(h1+h3>=r.height&&r.height>=2*N,"sum-height bound");
      paired.push({kind:j===0?"identity":j===1?"complement":"seeded",h1,h3,combined:r.height,lower:2*N});
    }
    // Directly verify both attaining three-site witnesses in grouped
    // dimensions. Test every term's exact columns, independently of height.
    const XP=mat(n,n,(i,j)=>zn[i][co[j]]);
    const A=[zn,XP,zn],B=[XP,zn,zn];
    for(const [p,ms] of [[id,[mn,mn,eye(n)]],[co,[eye(n),eye(n),mn]]]){
      for(let i=0;i<3;i++){
        ck(meq(mm(ms[i],A[i]),permMatrix(B[i],p,ones)),"three-site attaining witness");
        witnessEntries+=n*n;unitControls++;
      }
    }
    records.push({N,dimension:n,proved_lower:2*N,unweighted_height:base.height,weighted:weightedResults,arbitrary_permutation:paired,attained_G:2*N,attained_G_fixed_id:4*N});
  }
  // Larger witness height checks without enumerating 2^N square matrices.
  // Nonzero entries of M^tensor N are exactly w^k, 0<=k<=N, with
  // extremal entries 1 and w^N.
  let monomialChecks=0;
  const larger=[8,16,32,64,128].map(N=>{
    const hs=places.map(p=>Math.min(...Array.from({length:N+1},(_,k)=>val(pow(w,k),p))));
    monomialChecks+=3*(N+1);
    const h=-hs.reduce((a,b)=>a+b,0);
    ck(h===2*N,"monomial witness height");
    return {N,content:hs,height:h};
  });
  return {status:"PASS",seed:"0xc52c891d",field:"F2(x)[y]/(y^2+y+x^3)",series_precision:256,weighted_complement_certificates:maps,zero_place_coefficients_checked:inductionChecks,zero_place_formula_checks:zeroPlaceFormulaChecks,maximal_support_identities:maximalSupportChecks,arbitrary_permutation_gram_cases:gramCases,gram_matrix_entries_checked:gramEntries,exact_witness_entries_checked:witnessEntries,three_site_factor_checks:unitControls,monomial_valuation_checks:monomialChecks,records,larger};
}
console.log(JSON.stringify(run(),null,2));
