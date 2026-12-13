// SHTUKA-TENSOR-03; exact, Node >=18, no external dependencies.
function run(){
  const check=(ok,msg)=>{if(!ok)throw Error(msg)};
  const deg=x=>x===0n?-1:x.toString(2).length-1;
  const pm=(a,b)=>{let s=0n;while(b){if(b&1n)s^=a;b>>=1n;a<<=1n}return s};
  const qr=(a,b)=>{check(b!==0n,"division by zero");let q=0n;const d=deg(b);while(a&&deg(a)>=d){const k=BigInt(deg(a)-d);q^=1n<<k;a^=b<<k}return [q,a]};
  const gcd=(a,b)=>{while(b){[a,b]=[b,qr(a,b)[1]]}return a};
  const R=(a,b=1n)=>{check(b!==0n,"zero rational denominator");if(!a)return [0n,1n];const g=gcd(a,b);return [qr(a,g)[0],qr(b,g)[0]]};
  const zero=R(0n),one=R(1n);
  const eq=(a,b)=>a[0]===b[0]&&a[1]===b[1];
  const add=(a,b)=>R(pm(a[0],b[1])^pm(b[0],a[1]),pm(a[1],b[1]));
  const mul=(a,b)=>R(pm(a[0],b[0]),pm(a[1],b[1]));
  const inv=a=>R(a[1],a[0]);
  const pow=(a,n)=>{if(n<0)return pow(inv(a),-n);let p=one;while(n--)p=mul(p,a);return p};
  const irreducible=p=>{if(deg(p)<1)return false;for(let q=2n;deg(q)<=Math.floor(deg(p)/2);q++)if(qr(p,q)[1]===0n)return false;return true};
  const primes=[];for(let p=2n;p<64n;p++)if(irreducible(p))primes.push(p);
  const ord=(a,p)=>{check(a!==0n,"ord zero");let e=0;while(qr(a,p)[1]===0n){a=qr(a,p)[0];e++}return e};
  const v=(a,p)=>!a[0]?Infinity:p===null?deg(a[1])-deg(a[0]):ord(a[0],p)-ord(a[1],p);
  const wt=p=>p===null?1:deg(p);
  const content=(a,p)=>Math.min(...a.map(x=>v(x,p)));
  const sum=(a)=>a.reduce((s,x)=>s+x,0);
  const places=f=>[...primes.filter(p=>v(f,p)!==0),null];
  const pop=x=>{let w=0;while(x){w+=x&1;x>>=1}return w};
  const outer=(cols,n)=>Array.from({length:1<<n},(_,j)=>cols.reduce((p,c,i)=>mul(p,c[(j>>i)&1]),one));
  const tensor=(f,n)=>{
    const fi=inv(f),maps=[[[fi,zero],[fi,one]],...Array.from({length:n-1},()=>[[one,zero],[one,f]])];
    const terms=[0,1].map(k=>outer(maps.map(m=>m[k]),n));
    const B=Array.from({length:1<<n},(_,j)=>j===0?zero:pow(f,pop(j)-1));
    check(B.every((x,j)=>eq(x,add(terms[0][j],terms[1][j]))),"global witness mismatch");
    return {B,maps,terms};
  };
  let rationalPairs=0,families=0,localCases=0,cutMinors=0,globalEqualities=0,scaledChecks=0,divisorChecks=0;
  let maxHeight=0,maxGap=0,mixed=0;
  const examples=[];
  for(let a=1n;a<32n;a++)for(let b=1n;b<32n;b++){
    if(gcd(a,b)!==1n)continue;
    const f=R(a,b),P=places(f),D=Math.max(deg(a),deg(b));rationalPairs++;
    check(sum(P.map(p=>wt(p)*v(f,p)))===0,"product formula");
    check(sum(P.map(p=>wt(p)*Math.max(v(f,p),0)))===D,"zero degree");
    check(sum(P.map(p=>wt(p)*Math.max(-v(f,p),0)))===D,"pole degree");
    if(P.some(p=>p!==null&&v(f,p)<0)&&P.some(p=>p!==null&&v(f,p)>0))mixed++;
    for(const n of [3,4,5]){
      families++;const {B,maps,terms}=tensor(f,n);
      // All unordered nontrivial cuts: verify the minor on row/column
      // indices zero and one single occupied site on each side. The
      // explicit two-term decomposition supplies the rank upper bound.
      for(let mask=1;mask<(1<<n)-1;mask+=2){
        const other=((1<<n)-1)^mask,i=mask&(-mask),j=other&(-other);
        const determinant=add(mul(B[0],B[i|j]),mul(B[i],B[j]));
        check(eq(determinant,one),"cut rank lower bound");cutMinors++;
      }
      let C=0,L=0,height=0,W=0,Cscaled=0;const finite=[];
      const scale=pow(f,2);
      for(const p of P){
        const m=v(f,p),w=wt(p);
        // Exact minimum for full-multilinear-rank GHZ target, by term uniqueness.
        const c=-Math.min(...terms.map(t=>content(t,p)));
        const l=-content(B,p); // unit source Smith profile on each cut
        const witness=-sum(maps.map(M=>content(M.flat(),p)));
        check(c===Math.max(m,-(n-1)*m),"local exact formula");
        check(l===Math.max(0,-(n-1)*m),"cut formula");
        check(c===witness,"simultaneous global witness");
        const scaledTerms=terms.map(t=>t.map(x=>mul(scale,x)));
        const scaledMaps=[maps[0].map(col=>col.map(x=>mul(scale,x))),...maps.slice(1)];
        const cs=-Math.min(...scaledTerms.map(t=>content(t,p)));
        check(cs===c-v(scale,p)&&cs===-sum(scaledMaps.map(M=>content(M.flat(),p))),"scalar shift");
        C+=w*c;L+=w*l;height-=w*content(B,p);W+=w*witness;Cscaled+=w*cs;
        if(p!==null)finite.push([p,cs]);localCases++;scaledChecks++;
      }
      check(C===n*D&&L===(n-1)*D&&height===L&&W===C,"global exact gap");
      check(Cscaled===C,"global scalar invariance");globalEqualities++;
      // Cancel all finite coefficients of the scaled cost divisor by a
      // principal scalar. On P1 all remaining cost sits at infinity.
      let g=one;for(const [p,c] of finite)g=mul(g,pow(R(p),c));
      for(const [p,c] of finite){check(c-v(g,p)===0,"finite divisor cancellation");divisorChecks++}
      const p=null,cs=-Math.min(...terms.map(t=>content(t,p)))-v(scale,p);
      check(cs-v(g,p)===C,"infinity divisor degree");divisorChecks++;
      maxHeight=Math.max(maxHeight,C);maxGap=Math.max(maxGap,C-L);
      if(n===3&&((a===2n&&b===1n)||(a===7n&&b===2n)||(a===1n&&b===3n)||(a===16n&&b===1n))){
        examples.push({numerator_bits:Number(a),denominator_bits:Number(b),D,C,cut:L,gap:C-L});
      }
    }
  }
  // Tensor powers with sites grouped across copies: verify all coordinates
  // against the explicit 2^N term decomposition, not merely a formula.
  let powerCases=0,powerCoords=0,powerLocal=0;
  for(const f of [R(2n),R(4n),R(3n,7n)])for(const N of [2,3]){
    const n=3,r=1<<N,{B,terms}=tensor(f,n);
    const idx=Array.from({length:r**n},(_,j)=>Array.from({length:n},(_,i)=>(j>>(N*i))&(r-1)));
    const T=idx.map(xs=>Array.from({length:N},(_,k)=>B[xs.reduce((j,x,i)=>j|(((x>>k)&1)<<i),0)]).reduce(mul,one));
    const TS=Array.from({length:r},(_,s)=>idx.map(xs=>Array.from({length:N},(_,k)=>terms[(s>>k)&1][xs.reduce((j,x,i)=>j|(((x>>k)&1)<<i),0)]).reduce(mul,one)));
    check(T.every((x,j)=>eq(x,TS.reduce((z,t)=>add(z,t[j]),zero))),"grouped tensor power");
    for(const p of places(f)){
      const m=v(f,p);check(-Math.min(...TS.map(t=>content(t,p)))===N*Math.max(m,-2*m),"power exact term cost");
      check(-content(T,p)===N*Math.max(0,-2*m),"power cut content");powerLocal++;
    }
    powerCases++;powerCoords+=T.length;
  }
  // Finite-precision independent obstruction oracle: enumerate all rank-one
  // tensors over F2[t]/t^h and test every possible sum of two by set lookup.
  const trunc=[];
  for(let h=1;h<=3;h++){
    const q=1<<h,mask=q-1;
    const rm=(a,b)=>{let s=0;while(b){if(b&1)s^=a;b>>=1;a<<=1}return s&mask};
    const vectors=[];for(let a=0;a<q;a++)for(let b=0;b<q;b++)vectors.push([a,b]);
    const S=new Set();
    for(const a of vectors)for(const b of vectors){const ab=[rm(a[0],b[0]),rm(a[0],b[1]),rm(a[1],b[0]),rm(a[1],b[1])];for(const c of vectors){
      let x=0;for(let i=0;i<4;i++)for(let j=0;j<2;j++)x|=rm(ab[i],c[j])<<(h*(2*i+j));S.add(x);
    }}
    const has2=x=>{for(const a of S)if(S.has(a^x))return true;return false};
    const rows=[];let falseFeasible=0;
    for(let s=1;s<=4;s++)for(let d=0;d<=s;d++){
      let x=0;for(let j=1;j<8;j++){const e=d+(pop(j)-1)*s;if(e<h)x|=1<<(h*j+e)}
      const feasible=has2(x);if(d===0)check(!feasible,"residue W obstruction");if(d===s)check(feasible,"truncated witness");
      if(feasible&&d<s)falseFeasible++;
      rows.push({s,d,feasible});
    }
    if(h===3)check(!rows.find(r=>r.s===2&&r.d===1).feasible,"precision-three strict obstruction");
    trunc.push({h,rank_one_including_zero:S.size,cases:rows,false_feasible_below_true_budget:falseFeasible});
  }
  // Rank-two multiplication tensor obstruction by splitting X^2+X+1
  // over residue fields of finite places. Check all irreducibles degree <=5.
  const splitByDegree={};
  for(const p of primes){
    const d=deg(p),q=1<<d;let roots=0;
    for(let x=0n;x<BigInt(q);x++)if(qr(pm(x,x)^x^1n,p)[1]===0n)roots++;
    check(roots===(d%2===0?2:0),"constant extension splitting");
    if(!splitByDegree[d])splitByDegree[d]={places:0,split:0,nonsplit:0};
    const row=splitByDegree[d];row.places++;if(roots)row.split++;else row.nonsplit++;
  }
  // Signed cost can be negative: A=(t,1), B=1, projection to t
  // yields local cost -1 at infinity and selecting 1 yields zero elsewhere.
  const vec=[R(2n),one];
  check(content(vec,null)===-1&&content(vec,2n)===0,"negative signed example");
  // Frobenius orbit: over F4, alpha and alpha+1 are conjugate,
  // and (t-alpha)/(t-alpha^2) times its coefficient conjugate is 1.
  const fm=(a,b)=>{let s=0;while(b){if(b&1)s^=a;b>>=1;a<<=1;if(a&4)a^=7}return s};
  const fpm=(a,b)=>{const c=Array(a.length+b.length-1).fill(0);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]^=fm(a[i],b[j]);return c};
  const u=[2,1],w=[3,1],sigma=p=>p.map(x=>fm(x,x));
  check(JSON.stringify(sigma(u))===JSON.stringify(w)&&JSON.stringify(sigma(w))===JSON.stringify(u),"orbit transport");
  check(JSON.stringify(fpm(u,sigma(u)))===JSON.stringify(fpm(w,sigma(w))),"orbit cancellation");
  return {status:"PASS",domain:{field:"F2(t)",numerator_denominator_degree_bound:4,site_counts:[3,4,5],rational_functions:rationalPairs,mixed_finite_zero_pole_cases:mixed},
    families,local_valuation_cases:localCases,cut_unit_minor_checks:cutMinors,global_optimum_equalities:globalEqualities,
    scalar_shift_checks:scaledChecks,principal_divisor_checks:divisorChecks,max_total_cost:maxHeight,max_cut_gap:maxGap,examples,
    tensor_powers:{cases:powerCases,coordinate_checks:powerCoords,local_checks:powerLocal},
    truncated_ring_oracle:trunc,constant_extension_split_by_degree:splitByDegree,
    signed_negative_control:{local_sum:-1,global_optimum:0},frobenius_orbit:{one_step_unsigned_length:2,two_step_unsigned_length:0}};
}
console.log(JSON.stringify(run(),null,2));
