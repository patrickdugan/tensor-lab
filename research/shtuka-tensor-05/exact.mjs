// SHTUKA-TENSOR-05; Node >=18, no external dependencies.
function run(){
  const ck=(ok,msg)=>{if(!ok)throw Error(msg)};
  const deg=a=>a===0n?-1:a.toString(2).length-1;
  const pm=(a,b)=>{let s=0n;while(b){if(b&1n)s^=a;b>>=1n;a<<=1n}return s};
  const qr=(a,b)=>{ck(b!==0n,"zero denominator");let q=0n,d=deg(b);while(a&&deg(a)>=d){const k=BigInt(deg(a)-d);q^=1n<<k;a^=b<<k}return [q,a]};
  const gcd=(a,b)=>{while(b)[a,b]=[b,qr(a,b)[1]];return a};
  const R=(a,b=1n)=>{ck(b!==0n,"zero rational denominator");if(!a)return [0n,1n];let g=gcd(a,b);return [qr(a,g)[0],qr(b,g)[0]]};
  const z=R(0n),o=R(1n),s=R(2n);
  const re=(a,b)=>a[0]===b[0]&&a[1]===b[1];
  const ra=(a,b)=>R(pm(a[0],b[1])^pm(b[0],a[1]),pm(a[1],b[1]));
  const rm=(a,b)=>R(pm(a[0],b[0]),pm(a[1],b[1]));
  const ri=a=>R(a[1],a[0]);
  const rp=(a,n)=>{if(n<0)return rp(ri(a),-n);let b=o;while(n){if(n%2)b=rm(b,a);a=rm(a,a);n=Math.floor(n/2)}return b};
  // Exact quadratic algebra with root satisfying root^2=c0+c1*root.
  const quad=(c0,c1)=>{
    const q=(a,b=z)=>[a,b],zero=q(z),one=q(o),variable=q(s),root=q(z,o);
    const eq=(a,b)=>re(a[0],b[0])&&re(a[1],b[1]);
    const add=(a,b)=>q(ra(a[0],b[0]),ra(a[1],b[1]));
    const mul=(a,b)=>{const ac=rm(a[1],b[1]);return q(ra(rm(a[0],b[0]),rm(ac,c0)),ra(ra(rm(a[0],b[1]),rm(a[1],b[0])),rm(ac,c1)))};
    const inv=a=>{
      const c=q(ra(a[0],rm(a[1],c1)),a[1]),norm=mul(a,c);
      ck(re(norm[1],z)&&!re(norm[0],z),"nonzero quadratic norm");
      return q(rm(c[0],ri(norm[0])),rm(c[1],ri(norm[0])));
    };
    const pow=(a,n)=>{if(n<0)return pow(inv(a),-n);let b=one;while(n){if(n%2)b=mul(b,a);a=mul(a,a);n=Math.floor(n/2)}return b};
    return {q,zero,one,variable,root,eq,add,mul,inv,pow};
  };
  // Model A: F2(u)[w], w=1/x, w^2+u*w=1/u.
  const F=quad(ri(s),s),u=F.variable,w=F.root,v=F.add(u,w);
  ck(F.eq(F.mul(F.mul(u,v),w),F.one),"u*v*w relation");
  // Model B: F2(x)[y], y^2+y=x^3, independent coordinate model.
  const E=quad(rp(s,3),o),x=E.variable,y=E.root,ix=E.inv(x),
    eu=E.mul(y,ix),ev=E.mul(E.add(y,E.one),ix);
  ck(E.eq(E.add(eu,ev),ix),"coordinate relation");
  const mat=(m,n,f)=>Array.from({length:m},(_,i)=>Array.from({length:n},(_,j)=>f(i,j)));
  const sum=(K,cs)=>cs.reduce((a,b)=>K.add(a,b),K.zero);
  const product=(K,cs)=>cs.reduce((a,b)=>K.mul(a,b),K.one);
  const mm=(K,A,B)=>mat(A.length,B[0].length,(i,j)=>sum(K,A[i].map((a,k)=>K.mul(a,B[k][j]))));
  const mv=(K,A,b)=>A.map(row=>sum(K,row.map((a,j)=>K.mul(a,b[j]))));
  const meq=(K,A,B)=>A.every((row,i)=>row.every((a,j)=>K.eq(a,B[i][j])));
  const det=(K,A)=>K.add(K.mul(A[0][0],A[1][1]),K.mul(A[0][1],A[1][0]));
  const mi=(K,A)=>{const d=K.inv(det(K,A));return [[A[1][1],A[0][1]],[A[1][0],A[0][0]]].map(row=>row.map(a=>K.mul(d,a)))};
  const diag=(K,a,b)=>[[a,K.zero],[K.zero,b]];
  const I=diag(E,E.one,E.one),P=[[E.zero,E.one],[E.one,E.zero]];
  // Exact local valuations via leading nonzero coefficients. Fail closed
  // if the truncated formal series does not determine the valuation.
  const H=256n,mask=(1n<<H)-1n;
  let series=0n;for(let j=3n;j<H;j*=2n)series|=1n<<j;
  ck(((series^pm(series,series)^8n)&mask)===0n,"local relation");
  const lead=a=>{ck(a!==0n,"unresolved valuation");let n=0;while(!(a&1n)){a>>=1n;n++}return n};
  const val=(a,place)=>{
    if(E.eq(a,E.zero))return Infinity;
    const den=pm(a[0][1],a[1][1]),aa=pm(a[0][0],a[1][1]),bb=pm(a[1][0],a[0][1]);
    if(place==="O")return 2*deg(den)-Math.max(aa?2*deg(aa):-Infinity,bb?2*deg(bb)+3:-Infinity);
    ck(place==="P"||place==="Q","unknown place");
    const yy=series^(place==="Q"?1n:0n),num=(aa^pm(bb,yy))&mask;
    return lead(num)-lead(den);
  };
  const cont=(xs,p)=>Math.min(...xs.map(a=>val(a,p)));
  const denomXOnly=a=>a.every(r=>r[1]!==0n&&(r[1]&(r[1]-1n))===0n);
  const powers=(K,a,N)=>{const b=[K.one];for(let i=0;i<N;i++)b.push(K.mul(b[i],a));return b};
  // Compute coefficient rows, not exponentially large tensor powers.
  const Ns=[...Array.from({length:32},(_,i)=>i+1),48,64];
  let rows=0,coeffs=0,independentRows=0,independentCoeffs=0,nonconstantMatrices=0;
  const regularization=[];
  for(const N of Ns){
    const k=Math.floor((N+1)/3),r=N-3*k;
    ck(Math.abs(r)<=1,"nearest multiple");
    const up=powers(F,u,N),vp=powers(F,v,N),g=F.pow(F.mul(u,F.inv(v)),k);
    const A=up,B=vp.map(a=>F.mul(g,a));
    const encoded=[],M=[];
    for(let j=0;j<=N;j++){
      const [a,b]=B[j];
      ck(a[1]===1n&&b[1]===1n&&deg(a[0])<=N&&deg(b[0])<=N,"bounded polynomial coefficients");
      encoded.push([a[0],b[0]]);
      const row=Array.from({length:N+1},(_,i)=>F.q(R((a[0]>>BigInt(i))&1n),R((b[0]>>BigInt(i))&1n)));
      M.push(row);
      ck(F.eq(sum(F,row.map((c,i)=>F.mul(c,A[i]))),B[j]),"u-model row witness");rows++;coeffs+=row.length;
    }
    const distinct=new Set(M.flat().filter(c=>!F.eq(c,F.zero)).map(c=>Number(c[0][0])+2*Number(c[1][0])));
    ck(distinct.size>=2,"projectively nonconstant coefficient matrix");nonconstantMatrices++;
    if(N<=16||N===32||N===64){
      const eup=powers(E,eu,N),evp=powers(E,ev,N),eg=E.pow(E.mul(y,E.inv(E.add(y,E.one))),k);
      for(let j=0;j<=N;j++){
        const [a,b]=encoded[j];
        const rr=Array.from({length:N+1},(_,i)=>E.add((a>>BigInt(i))&1n?E.one:E.zero,(b>>BigInt(i))&1n?ix:E.zero));
        ck(E.eq(sum(E,rr.map((c,i)=>E.mul(c,eup[i]))),E.mul(eg,evp[j])),"independent x,y witness");
        independentRows++;independentCoeffs+=rr.length;
      }
    }
    const ga=E.pow(E.mul(y,E.inv(E.add(y,E.one))),k);
    const gv=["P","Q","O"].map(p=>val(ga,p));
    ck(gv[0]===3*k&&gv[1]===-3*k&&gv[2]===0,"principal scalar divisor");
    const residual=[N-gv[0],-N-gv[1],-gv[2]];
    ck(residual.reduce((a,b)=>a+b,0)===0&&residual.reduce((a,b)=>a+Math.max(b,0),0)===(N%3===0?0:1),"residual divisor");
    if([1,2,3,4,6,12,24,32,48,64].includes(N))
      regularization.push({N,k,residual,positive_divisor_degree:N%3===0?0:1,local_sum:0,global_height:2,matrix_shape:[N+1,N+1],nonzero_entry_types:[...distinct].sort()});
  }
  const a=[x,y],b=[x,E.add(y,E.one)];
  const X=[[a[0],b[0]],[a[1],b[1]]],XP=mm(E,X,P);
  ck(E.eq(det(E,X),x),"basis determinant");
  const M=[[E.one,E.zero],[ix,E.one]];
  ck(meq(E,mm(E,M,X),XP)&&meq(E,mm(E,M,M),I),"global swap");
  ck(M.flat().every(denomXOnly)&&["P","Q","O"].reduce((h,p)=>h-cont(M.flat(),p),0)===2,"global swap height");
  const U={P:mm(E,X,diag(E,ix,E.one)),Q:mm(E,X,diag(E,E.one,ix))};
  const S={P:mm(E,mm(E,U.P,P),mi(E,U.P)),Q:mm(E,mm(E,U.Q,P),mi(E,U.Q)),O:M};
  const SX=[X,XP,X],SY=[XP,X,X],id=[0,1],sw=[1,0];
  const coords=(K,bases)=>Array.from({length:8},(_,j)=>sum(K,[0,1].map(k=>product(K,bases.map((A,i)=>A[(j>>i)&1][k])))));
  const B=coords(E,SY);
  let squareCoordinates=0,squareFactorChecks=0;
  const localMaps=[];
  function verifyMaps(maps,perm){
    const actual=SX.map((X,i)=>mm(E,maps[i],X));
    ck(coords(E,actual).every((c,j)=>E.eq(c,B[j])),"full square tensor equality");squareCoordinates+=8;
    for(let j=0;j<2;j++){
      const lambdas=actual.map((A,i)=>E.mul(A[0][j],E.inv(SY[i][0][perm[j]])));
      ck(E.eq(product(E,lambdas),E.one),"common term scalar product");
      for(let i=0;i<3;i++)for(let q=0;q<2;q++){
        ck(E.eq(actual[i][q][j],E.mul(lambdas[i],SY[i][q][perm[j]])),"term match");squareFactorChecks++;
      }
    }
  }
  for(const p of ["P","Q","O"]){
    const L=[S[p],mi(E,S[p]),I];
    ck(L.every(A=>cont(A.flat(),p)===0&&val(det(E,A),p)===0),"local unimodularity");
    verifyMaps(L,id);
    localMaps.push({place:p,map_contents:L.map(A=>cont(A.flat(),p)),det_orders:L.map(A=>val(det(E,A),p))});
  }
  verifyMaps([M,M,I],id);verifyMaps([I,I,M],sw);
  ck([M,I].every(A=>A.flat().every(denomXOnly)),"outside-support certificate");
  const constMaps=[];
  for(let m=0;m<16;m++){
    const C=mat(2,2,(i,j)=>(m>>(2*i+j))&1?E.one:E.zero);
    const ca=mv(E,C,a),cb=mv(E,C,b);
    const projective=(A,B)=>A.some(c=>!E.eq(c,E.zero))&&E.eq(E.add(E.mul(A[0],B[1]),E.mul(A[1],B[0])),E.zero);
    if(projective(ca,b)&&projective(cb,a))constMaps.push(m);
  }
  ck(constMaps.length===0,"constant swap obstruction");
  // Exact elliptic group law over F4. O is null.
  const fm=(a,b)=>{let v=0;while(b){if(b&1)v^=a;b>>=1;a<<=1;if(a&4)a^=7}return v};
  const fs=a=>fm(a,a),fe=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
  const finv=a=>{ck(a!==0,"zero field inverse");return fs(a)};
  const neg=a=>a===null?null:[a[0],a[1]^1];
  const plus=(a,b)=>{
    if(a===null)return b;if(b===null)return a;
    if(a[0]===b[0]&&a[1]!==b[1])return null;
    const l=fe(a,b)?fs(a[0]):fm(a[1]^b[1],finv(a[0]^b[0]));
    const nu=a[1]^fm(l,a[0]),xx=fs(l)^a[0]^b[0],yy=fm(l,xx)^nu^1;
    ck((fs(yy)^yy)===fm(fs(xx),xx),"elliptic closure");return [xx,yy];
  };
  const ep=[null];for(let a=0;a<4;a++)for(let b=0;b<4;b++)if((fs(b)^b)===fm(fs(a),a))ep.push([a,b]);
  const frob=a=>a===null?null:a.map(fs);
  let assoc=0,transport=0;
  for(const a of ep)for(const b of ep){
    ck(fe(frob(plus(a,b)),plus(frob(a),frob(b))),"Frobenius group transport");transport++;
    for(const c of ep){ck(fe(plus(plus(a,b),c),plus(a,plus(b,c))),"elliptic associativity");assoc++}
  }
  const D=plus([0,0],neg([0,1]));
  ck(D!==null&&plus(D,D)!==null&&plus(plus(D,D),D)===null,"exact Picard class order three");
  ck(fe(frob(D),D),"coefficient Frobenius fixes class");
  return {status:"PASS",
    regularization:{N_values:Ns,matrices:Ns.length,rows,coefficient_slots:coeffs,independent_x_y_rows:independentRows,independent_x_y_coefficient_slots:independentCoeffs,nonconstant_matrices:nonconstantMatrices,examples:regularization},
    square_orbit:{shape:[2,2,2],local_maps:localMaps,tensor_coordinates:squareCoordinates,term_factor_checks:squareFactorChecks,constant_maps_checked:16,constant_swap_solutions:constMaps.length,proved_C:0,proved_G_fixed_identity:4,proved_G_fixed_swap:2,proved_G:2},
    elliptic_group:{F2_points:ep.filter(a=>a===null||a.every(x=>x<2)).length,F4_points:ep.length,associativity_checks:assoc,coefficient_Frobenius_checks:transport,P_minus_Q:D,class_order:3}};
}
console.log(JSON.stringify(run(),null,2));
