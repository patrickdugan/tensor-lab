// SHTUKA-TENSOR-02, Node >=18; no dependencies.
function run(){
  const assert=(b,m)=>{if(!b)throw Error(m)};
  const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
  // F4 = F2[a]/(a^2+a+1), coefficients 0,1,a,a+1.
  const fm=(a,b)=>{let s=0;while(b){if(b&1)s^=a;b>>=1;a<<=1;if(a&4)a^=7}return s};
  const fs=a=>fm(a,a);
  // Exact F4[t]: two bits per coefficient, XOR addition, unbounded BigInt.
  const pm=(a,b)=>{let s=0n,shift=0n;while(b){let c=Number(b&3n),u=a,pos=shift;
    while(u){s^=BigInt(fm(Number(u&3n),c))<<pos;u>>=2n;pos+=2n}b>>=2n;shift+=2n}return s};
  const coeff=(a,i)=>Number((a>>BigInt(2*i))&3n);
  const val=a=>{if(a===0n)return Infinity;let v=0;while((a&3n)===0n){v++;a>>=2n}return v};
  const mono=k=>1n<<BigInt(2*k);
  const sigma=a=>{let s=0n,k=0n;while(a){s|=BigInt(fs(Number(a&3n)))<<k;a>>=2n;k+=2n}return s};
  const mat=(m,n,f)=>Array.from({length:m},(_,i)=>Array.from({length:n},(_,j)=>f(i,j)));
  const mm=(A,B)=>mat(A.length,B[0].length,(i,j)=>A[i].reduce((s,x,k)=>s^pm(x,B[k][j]),0n));
  const kp=(A,B)=>mat(A.length*B.length,A[0].length*B[0].length,(i,j)=>pm(A[Math.floor(i/B.length)][Math.floor(j/B[0].length)],B[i%B.length][j%B[0].length]));
  const ds=(A,B)=>mat(A.length+B.length,A[0].length+B[0].length,(i,j)=>i<A.length&&j<A[0].length?A[i][j]:i>=A.length&&j>=A[0].length?B[i-A.length][j-A[0].length]:0n);
  const diag=(a,n=2)=>mat(n,n,(i,j)=>i===j&&i<a.length?mono(a[i]):0n);
  const combos=(n,k)=>{const r=[];function go(a,s){if(a.length===k){r.push(a);return}for(let i=s;i<=n-(k-a.length);i++)go([...a,i],i+1)}go([],0);return r};
  const det=A=>{if(A.length===0)return 1n;if(A.length===1)return A[0][0];return A[0].reduce((s,x,j)=>x?s^pm(x,det(A.slice(1).map(r=>r.filter((_,k)=>k!==j)))):s,0n)};
  const profile=A=>{
    const out=[];let prev=0;
    for(let k=1;k<=Math.min(A.length,A[0].length);k++){
      let v=Infinity;
      for(const I of combos(A.length,k))for(const J of combos(A[0].length,k)){
        v=Math.min(v,val(det(I.map(i=>J.map(j=>A[i][j])))));
        if(v===0)break;
      }
      if(v===Infinity)break;
      out.push(v-prev);prev=v;
    }
    assert(out.every((x,i)=>x>=0&&(!i||x>=out[i-1])),"invalid Smith exponents");
    return out;
  };
  const sort=a=>a.sort((x,y)=>x-y);
  const below=(a,b)=>b.length<=a.length&&b.every((x,i)=>x>=a[i]);
  const budget=(a,b)=>b.length>a.length?Infinity:Math.max(0,...b.map((x,i)=>a[i]-x));
  const pref=(a,k)=>a.slice(0,k).reduce((s,x)=>s+x,0);
  const count=(a,k)=>a.filter(x=>x<k).length;
  const H=(a,k)=>a.reduce((s,x)=>s+Math.max(0,k-x),0);
  // Independent oracle: multiplication modulo t^k as a block Toeplitz
  // matrix, followed by elimination over the residue field F4.
  const fieldRank=M=>{
    const A=M.map(r=>r.slice());let p=0;
    for(let j=0;j<A[0].length&&p<A.length;j++){
      let i=p;while(i<A.length&&!A[i][j])i++;if(i===A.length)continue;
      [A[p],A[i]]=[A[i],A[p]];const inv=fs(A[p][j]);
      for(let k=j;k<A[p].length;k++)A[p][k]=fm(A[p][k],inv);
      for(i=p+1;i<A.length;i++){const c=A[i][j];if(c)for(let k=j;k<A[i].length;k++)A[i][k]^=fm(c,A[p][k])}
      p++;
    }return p;
  };
  const truncRank=(A,k)=>fieldRank(mat(A.length*k,A[0].length*k,(i,j)=>{
    const d=i%k-j%k;return d<0?0:coeff(A[Math.floor(i/k)][Math.floor(j/k)],d);
  }));
  let oracleChecks=0,slopeChecks=0;
  const oracle=(A,a,K)=>{let prev=0;for(let k=1;k<=K;k++){const v=truncRank(A,k);assert(v===H(a,k),"truncation oracle");assert(v-prev===count(a,k),"slope oracle");prev=v;oracleChecks++;slopeChecks++}};
  const binary=[0n,1n,4n,5n];
  const M=Array.from({length:256},(_,s)=>mat(2,2,(i,j)=>binary[(s>>(2*(2*i+j)))&3]));
  const P=M.map(profile);const hist={};
  for(let i=0;i<M.length;i++){oracle(M[i],P[i],4);const s=JSON.stringify(P[i]);hist[s]=(hist[s]||0)+1}
  let comp=0,cb=0,detAdd=0;
  for(let i=0;i<M.length;i++)for(let j=0;j<M.length;j++){
    const c=profile(mm(M[i],M[j])),a=P[i],b=P[j];
    assert(below(a,c)&&below(b,c),"integral factorization");
    for(let k=1;k<=c.length;k++){assert(pref(c,k)>=pref(a,k)+pref(b,k),"Cauchy-Binet");cb++}
    if(a.length===2&&b.length===2){assert(c.length===2&&pref(c,2)===pref(a,2)+pref(b,2),"det additive");detAdd++}
    comp++;
  }
  let state=0x9e3779b9;const rng=()=>{state^=state<<13;state^=state>>>17;state^=state<<5;return state>>>0};
  const randPoly=()=>BigInt(rng()&63);
  let frob=0,gauges=0,tensors=0,sums=0;
  for(let i=0;i<256;i++){
    const m=1+(i%3),n=1+((i>>2)%3);
    const A=mat(m,n,randPoly),a=profile(A);
    const SA=A.map(r=>r.map(sigma)),FA=A.map(r=>r.map(x=>pm(x,x)));
    assert(eq(profile(SA),a),"coefficient Frob");
    assert(eq(profile(FA),a.map(x=>2*x)),"absolute Frob");frob+=2;
    oracle(A,a,5);
    const U=diag(Array(m).fill(0),m),V=diag(Array(n).fill(0),n);
    if(m>1)U[0][1]=randPoly();
    if(n>1)V[n-1][0]=randPoly();
    assert(eq(profile(mm(mm(U,A),V)),a),"unimodular gauge");gauges++;
    if(i<96){
      const B=mat(2,2,randPoly),b=profile(B),K=kp(A,B),D=ds(A,B);
      if(m<=2&&n<=2){
        const k=profile(K),d=profile(D);
        assert(eq(k,sort(a.flatMap(x=>b.map(y=>x+y)))),"Kronecker exponents");
        assert(eq(d,sort([...a,...b])),"direct sum exponents");tensors++;sums++;
        oracle(K,k,4);oracle(D,d,4);
      }
    }
  }
  const profiles=[...new Set([...P.map(JSON.stringify),JSON.stringify([0,4]),JSON.stringify([2,5]),JSON.stringify([4]),JSON.stringify([3,3])])].map(JSON.parse);
  let budgets=0,rankIncrease=0,minimalChecks=0;
  for(const a of profiles)for(const b of profiles){
    const c=budget(a,b);
    if(c===Infinity){rankIncrease++;continue}
    const U=mat(2,2,(i,j)=>i===j&&i<b.length?mono(b[i]+c-a[i]):0n);
    const C=mm(U,diag(a)),expected=diag(b.map(x=>x+c));
    assert(C.every((r,i)=>r.every((x,j)=>x===expected[i][j])),"budget witness");
    for(let d=0;d<c;d++){assert(!below(a,b.map(x=>x+d)),"budget minimality");minimalChecks++}
    budgets++;
  }
  const A=diag([0,1]),B=diag([1,0]);
  const aligned=profile(mm(A,A)),crossed=profile(mm(A,B));
  assert(eq(aligned,[0,2])&&eq(crossed,[1,1]),"composition examples");
  const num=4n^2n,den=4n^3n;
  assert(sigma(num)===den&&sigma(den)===num,"leg orbit");
  assert(pm(num,sigma(num))===pm(den,sigma(den)),"Frobenius orbit cancellation");
  // The two distinct monic linear factors have simple roots.
  const evalAt=(p,x)=>{let s=0,a=1;while(p){s^=fm(Number(p&3n),a);a=fm(a,x);p>>=2n}return s};
  assert(evalAt(num,2)===0&&evalAt(den,2)!==0&&evalAt(den,3)===0&&evalAt(num,3)!==0,"disjoint simple legs");
  return {status:"PASS",field:"F4 exact polynomial arithmetic",binary_matrix_domain:256,
    binary_profile_histogram:hist,ordered_compositions:comp,cauchy_binet_inequalities:cb,determinant_additivity:detAdd,
    truncation_oracle_checks:oracleChecks,truncation_slope_checks:slopeChecks,frobenius_checks:frob,
    unimodular_gauge_checks:gauges,kronecker_profile_checks:tensors,direct_sum_profile_checks:sums,
    budget_profiles:profiles.length,budget_witnesses:budgets,rank_increase_cases:rankIncrease,strictly_smaller_budgets_excluded:minimalChecks,
    composition_examples:{aligned,crossed},frobenius_leg_orbit:{alpha_encoding:2,conjugate_encoding:3,one_step_total_absolute_defect:2,two_step_total_absolute_defect:0}};
}
console.log(JSON.stringify(run(),null,2));
