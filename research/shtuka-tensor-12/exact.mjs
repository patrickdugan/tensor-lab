// SHTUKA-TENSOR-12, Node >=18, no dependencies.
function run(){
  const ck=(ok,m)=>{if(!ok)throw Error(m)};
  // Coefficients 0,1,alpha,alpha+1 in F4; alpha^2=alpha+1.
  // All F2 calculations are in the fixed subfield of this same exact engine.
  const fm=(a,b)=>{let r=0;while(b){if(b&1)r^=a;b>>=1;a<<=1;if(a&4)a^=7}return r};
  const fi=a=>{ck(a!==0,"field inverse");return fm(a,a)};
  const deg=a=>a===0n?-1:Math.floor((a.toString(2).length-1)/2);
  const co=(a,k)=>Number((a>>BigInt(2*k))&3n);
  const sm=(a,b)=>{let c=0n,j=0n;while(a){c|=BigInt(fm(Number(a&3n),b))<<j;a>>=2n;j+=2n}return c};
  const pm=(a,b)=>{let s=0n,j=0n;while(b){s^=sm(a,Number(b&3n))<<j;b>>=2n;j+=2n}return s};
  const lc=a=>co(a,deg(a));
  const qr=(a,b)=>{ck(b!==0n,"poly denominator");let q=0n;const d=deg(b),v=fi(lc(b));while(a&&deg(a)>=d){const j=BigInt(2*(deg(a)-d)),c=fm(lc(a),v);q^=BigInt(c)<<j;a^=sm(b,c)<<j}return [q,a]};
  const div=(a,b)=>{const [q,r]=qr(a,b);ck(!r,"exact division");return q};
  const gcd=(a,b)=>{while(b)[a,b]=[b,qr(a,b)[1]];return a?sm(a,fi(lc(a))):0n};
  const lcm=(a,b)=>pm(div(a,gcd(a,b)),b);
  const R=(a,b=1n)=>{ck(b!==0n,"rational denominator");if(!a)return [0n,1n];let g=gcd(a,b);a=div(a,g);b=div(b,g);let u=fi(lc(b));return [sm(a,u),sm(b,u)]};
  const z=R(0n),o=R(1n),s=R(4n);
  const re=(a,b)=>a[0]===b[0]&&a[1]===b[1];
  const ra=(a,b)=>R(pm(a[0],b[1])^pm(b[0],a[1]),pm(a[1],b[1]));
  const rm=(a,b)=>R(pm(a[0],b[0]),pm(a[1],b[1]));
  const ri=a=>R(a[1],a[0]);
  // y^2+xy=x^3+1. Elements are reduced pairs in F4(x).
  const Q=(a,b=z)=>[a,b],zero=Q(z),one=Q(o),x=Q(s),y=Q(z,o),yp=Q(o,o);
  const eq=(a,b)=>re(a[0],b[0])&&re(a[1],b[1]),iz=a=>eq(a,zero);
  const add=(a,b)=>Q(ra(a[0],b[0]),ra(a[1],b[1]));
  const mul=(a,b)=>{const c=rm(a[1],b[1]);return Q(ra(rm(a[0],b[0]),rm(c,R(65n))),ra(ra(rm(a[0],b[1]),rm(a[1],b[0])),rm(c,s)))};
  const inv=a=>{const c=Q(ra(a[0],rm(a[1],s)),a[1]),n=mul(a,c);ck(re(n[1],z)&&n[0][0],"nonzero norm");return Q(rm(c[0],ri(n[0])),rm(c[1],ri(n[0])))};
  const pow=(a,k)=>{if(k<0)return pow(inv(a),-k);let r=one;while(k-- >0)r=mul(r,a);return r};
  const C=a=>Q(R(BigInt(a)));
  const enc=a=>a.map(r=>r.map(x=>x.toString(16)).join("/")).join(",");
  const fc=p=>{let a=0n;for(let j=0;j<=deg(p);j++)a|=BigInt(fm(co(p,j),co(p,j)))<<BigInt(2*j);return a};
  const conj=a=>a.map(r=>r.map(fc));

  // The ordinary elliptic curve E has four F2 points, indexed by multiples
  // of Q=(1,0): O,Q,P=(0,1),R=(1,1). Use names O,P,Q,R for class systems.
  const points=[null,[0,1],[1,0],[1,1]];
  const found=[null];for(let a=0;a<2;a++)for(let b=0;b<2;b++)if((fm(b,b)^fm(a,b))===(fm(fm(a,a),a)^1))found.push([a,b]);
  ck(found.length===4&&points.every(p=>found.some(q=>JSON.stringify(p)===JSON.stringify(q))),"rational points");
  const f=points.map(P=>P===null?x:mul(add(y,C(P[0]^P[1])),inv(add(x,C(P[0])))));
  function mon(h){const a=[];for(let j=0;j<=1;j++)for(let i=0;2*i+3*j<=h;i++)a.push(mul(pow(x,i),pow(y,j)));return a}
  function bases(h){ck(h>=1,"positive divisor degree");return points.map((P,i)=>h===1?[one]:P===null?mon(h):[...mon(h-1),f[i]]);}
  const basisNames=h=>[h+"O",(h-1)+"O+P",(h-1)+"O+Q",(h-1)+"O+R"];
  const bit=(a,i)=>Number((a>>BigInt(i))&1n);
  const parity=a=>{let p=0;while(a){a&=a-1n;p^=1}return p};
  let systems=0,rowsTotal=0,unknownsTotal=0,kernelChecks=0,weightChecks=0,axisChecks=0,combinations=0;
  function solve(U,V,N,B){
    const W=add(U,V),CC=mul(U,V),r=[W,CC,one],m=B.length,n=3**N;
    ck(m>=1&&B.every(a=>eq(a,conj(a))),"F2 basis");
    const terms=r.flatMap(a=>B.map(b=>mul(a,b))),raw=[];
    // Equality in F2(x)[y]/(y^2+y+x^3) iff both reduced components
    // vanish. Clear their denominators and collect every coefficient.
    for(let j=0;j<2;j++){
      const den=terms.reduce((a,b)=>lcm(a,b[j][1]),1n);
      const polys=terms.map(a=>pm(a[j][0],div(den,a[j][1])));
      for(let k=0;k<=Math.max(...polys.map(deg));k++){
        let row=0n;
        for(let l=0;l<polys.length;l++){const b=co(polys[l],k);ck(b<2,"binary coefficient");if(b)row|=1n<<BigInt(l);}
        if(row)raw.push(row);
      }
    }
    const piv=new Map(),rows=[];
    const top=a=>a.toString(2).length-1;
    for(let axis=0;axis<N;axis++){
      const step=3**axis;
      for(let pos=0;pos<n;pos++)if(Math.floor(pos/step)%3===0)for(const rr of raw){
        let row=0n;
        for(let d=0;d<3;d++)for(let j=0;j<m;j++)if(bit(rr,d*m+j))row|=1n<<BigInt((pos+d*step)*m+j);
        rows.push(row);
        while(row){let k=top(row);if(!piv.has(k)){piv.set(k,row);break}row^=piv.get(k);}
      }
    }
    const ps=[...piv.keys()].sort((a,b)=>a-b),out=[];
    for(let i=0;i<n*m;i++)if(!piv.has(i)){
      let b=1n<<BigInt(i);
      for(const p of ps)if(parity(b&piv.get(p)))b|=1n<<BigInt(p);
      out.push(b);
    }
    for(const b of out)for(const row of rows){ck(!parity(b&row),"nullspace basis certificate");kernelChecks++;}
    const coords=b=>Array.from({length:n},(_,i)=>B.reduce((s,a,j)=>bit(b,i*m+j)?add(s,a):s,zero));
    const evals=cs=>Array.from({length:1<<N},(_,l)=>{
      let a=zero;
      for(let T=0;T<1<<N;T++){
        let i=0,p=one;
        for(let j=0;j<N;j++)if(T&(1<<j)){i+=3**j;p=mul(p,l&(1<<j)?V:U);}
        a=add(a,mul(cs[i],p));
      }return a;
    });
    const dim=out.length;
    ck(dim<=20,"nullspace enumeration cap");
    const weights=out.map(b=>evals(coords(b)));
    let best=null,good=0;
    for(let j=1;j<1<<dim;j++){
      const ws=Array.from({length:1<<N},(_,l)=>weights.reduce((s,w,k)=>(j>>k)&1?add(s,w[l]):s,zero));
      combinations++;
      if(ws.every(w=>!iz(w))){good++;if(best===null)best=out.reduce((s,x,k)=>(j>>k)&1?s^x:s,0n);}
    }
    let cs=null,ws=null,masks=null;
    if(best!==null){
      cs=coords(best);ws=evals(cs);
      ck(ws.every(w=>!iz(w)&&eq(w,conj(w))),"exact full nonzero weights");
      weightChecks+=ws.length;
      for(let axis=0;axis<N;axis++){
        const step=3**axis;
        for(let pos=0;pos<n;pos++)if(Math.floor(pos/step)%3===0){
          ck(iz(add(add(mul(W,cs[pos]),mul(CC,cs[pos+step])),cs[pos+2*step])),"independent rational axis relation");
          axisChecks++;
        }
      }
      masks=Array.from({length:n},(_,i)=>Number((best>>BigInt(i*m))&((1n<<BigInt(m))-1n)));
    }
    systems++;rowsTotal+=rows.length;unknownsTotal+=n*m;
    return {unknowns:n*m,rows:rows.length,rank:piv.size,nullity:dim,full_weight_solutions:good,
      witness:best===null?null:best.toString(16),coordinate_masks:masks,
      coordinates:cs?.map(enc)??null,weights:ws?.map(enc)??null,
      raw_fiber_rows:raw.map(a=>a.toString(16)),pivot_columns:ps,nullspace_weight_zero_labels:weights.map(ws=>ws.map((w,i)=>iz(w)?i:-1).filter(i=>i>=0))};
  }

  const [p,r]=[f[1],f[3]],U=x,V=mul(add(x,y),inv(add(x,one))),W=add(U,V),CC=mul(U,V);
  const L=[[p,one,add(p,one)],[r,one,one]];
  const qw=a=>pow(a,4),t=[one,pow(x,2),mul(pow(add(add(y,x),one),2),inv(x)),mul(pow(yp,2),inv(x))];
  for(const l of L){ck(iz(add(add(mul(W,l[0]),mul(CC,l[1])),l[2])),"split line relation");ck([U,V].every(z=>!iz(add(l[0],mul(l[1],z)))),"split line full weight");}
  const minor=add(p,r);ck(!iz(minor),"generic independence");
  const H=L.map((l,i)=>l.map(a=>mul(t[i===0?1:3],qw(a))));
  const poleO=a=>iz(a)?-Infinity:Math.max(a[0][0]?2*deg(a[0][0]):-Infinity,a[1][0]?2*deg(a[1][0])+3:-Infinity);
  ck(H.every(l=>l.every(a=>a.every(r=>r[1]===1n)&&poleO(a)<=8)),"Frobenius split generators polynomial with pole cap");
  ck(H.every(l=>iz(add(add(mul(qw(W),l[0]),mul(qw(CC),l[1])),l[2]))),"lifted plane relation");

  // Exact fourth roots in F2(E). y^4=x^3*y+x^6+x^5+x^2+1.
  const y4=qw(y),F=R(0x1411n);
  // In two-bit encoding the polynomial x^6+x^5+x^2+1 is 0x1411.
  ck(re(y4[0],F)&&re(y4[1],R(64n)),"y fourth power");
  const proot=a=>{
    let b=0n;for(let j=0;j<=deg(a);j++){const v=co(a,j);if(!v)continue;if(j%4)return null;b|=BigInt(v)<<BigInt(2*(j/4));}return b;
  };
  const rroot=a=>{const n=proot(a[0]),d=proot(a[1]);return n===null||d===null?null:R(n,d);};
  let roots=0,rootFailures=0,weightsVerified=0,axesVerified=0;
  const root=a=>{
    const B=rm(a[1],R(1n,64n)),A=ra(a[0],rm(B,F)),b=rroot(B),c=rroot(A);
    if(b===null||c===null){rootFailures++;return null;}
    const v=Q(c,b);ck(eq(qw(v),a),"fourth root rechecked");roots++;return v;
  };
  const pop=j=>{let n=0;while(j){n+=j&1;j>>=1}return n;};
  const classIndex=[0,2,1,3];
  const evals=(l,z)=>add(l[0],mul(l[1],z));
  const descent=[];
  for(let N=1;N<=8;N++){
    const n=1<<N,h=2*N,classes=[];
    for(let T=0;T<4;T++){
      const allowed=[],rootScalars=[];
      for(let j=0;j<n;j++){
        const b=pop(j),a=N-b,ratio=mul(mul(pow(t[1],a),pow(t[3],b)),inv(t[T])),rr=root(ratio);
        const expected=(2*N+b)%4===classIndex[T];
        ck((rr!==null)===expected,"all twist membership");
        if(rr!==null){allowed.push(j);rootScalars.push(enc(rr));}
      }
      let witness=null;
      if(allowed.length){
        const j=allowed[0],b=pop(j),rr=root(mul(mul(pow(t[1],N-b),pow(t[3],b)),inv(t[T])));
        // Each pure tensor is full-weight, so no finite-field avoidance needed.
        for(let label=0;label<n;label++){
          let a=rr;for(let k=0;k<N;k++)a=mul(a,evals(L[(j>>k)&1],(label>>k)&1?V:U));
          ck(!iz(a),"all-weight exact scalar witness");weightsVerified++;
        }
        // Materialize full coefficient tensor for small powers and compare
        // fourth powers against all split generator coordinates.
        if(N<=3)for(let pos=0;pos<3**N;pos++){
          let a=rr,h=inv(t[T]);for(let k=0;k<N;k++){const d=Math.floor(pos/3**k)%3,b=(j>>k)&1;a=mul(a,L[b][d]);h=mul(h,H[b][d]);}
          ck(eq(qw(a),h),"full lifted tensor identity");axesVerified++;
        }
        witness={word:j,scalar:enc(rr)};
      }
      classes.push({divisor:basisNames(h)[T],class_multiple_Q:classIndex[T],dimension:allowed.length,allowed_words:allowed,root_scalars:rootScalars,witness});
    }
    ck(classes.reduce((s,r)=>s+r.dimension,0)===n,"partition");
    descent.push({N,h,classes});
  }
  const direct=[];
  for(let N=1;N<=3;N++)for(const h of [2*N-1,2*N,2*N+1]){
    const rs=bases(h).map((B,i)=>({divisor:basisNames(h)[i],...solve(U,V,N,B)}));
    for(let i=0;i<4;i++){
      const d=h<2*N?0:h===2*N?descent[N-1].classes[i].dimension:(1<<N)*(h-2*N);
      ck(rs[i].nullity===d&&Boolean(rs[i].witness)===(d>0),"independent direct Riemann-Roch agreement");
    }
    direct.push({N,h,systems:rs.map(s=>({divisor:s.divisor,rank:s.rank,nullity:s.nullity,full_weight_solutions:s.full_weight_solutions,witness:s.witness}))});
  }
  // Geometrically stable example on the same ordinary curve: u=x,v=y.
  const sw=add(x,y),sc=mul(x,y),fline=[add(add(pow(x,2),x),p),one,add(add(add(pow(x,2),one),y),p)];
  ck(iz(add(add(mul(pow(sw,2),fline[0]),mul(pow(sc,2),fline[1])),fline[2])),"explicit first Frobenius pullback line");
  const stable=[];
  for(const [N,h,exponent] of [[1,2,1],[1,3,1],[1,5,2],[1,10,4],[2,5,1],[2,6,1],[3,8,1]]){
    const B=bases(h),rs=B.map((b,i)=>({divisor:basisNames(h)[i],basis:b.map(enc),...solve(pow(x,exponent),pow(y,exponent),N,b)}));
    if(N===2&&h===5){
      ck(JSON.stringify(rs.map(r=>r.nullity))==="[1,1,0,0]"&&JSON.stringify(rs.map(r=>r.full_weight_solutions))==="[0,1,0,0]","unique optimal nontrivial twist");
      ck(JSON.stringify(rs[1].coordinate_masks)==="[22,18,24,18,1,17,24,17,29]","explicit stable two-copy receipt");
      ck(rs[0].nullspace_weight_zero_labels[0].includes(0)&&rs[0].nullspace_weight_zero_labels[0].includes(3),"alternating trivial-twist obstruction");
    }
    if(exponent===2||exponent===4)ck(rs.reduce((n,r)=>n+r.nullity,0)===1,"nonsplit pullback section count");
    stable.push({N,h,exponent,systems:rs});
  }
  return {status:"PASS",field:"F2(E), E:y^2+xy=x^3+1",encoding:"two bits per GF4 coefficient, low degree first, rational A(x)+B(x)y as hexadecimal numerator/denominator pairs",
    points,split:{u:enc(U),v:enc(V),lines:L.map(l=>l.map(enc)),minor:enc(minor),lifted_lines:H.map(l=>l.map(enc)),twist_functions:t.map(enc),descent,direct},
    stable:{frobenius_line:fline.map(enc),systems:stable,proved_cost_formula:"ceil(5N/2) for N>=1"},
    fourth_root_checks:roots,fourth_root_exclusions:rootFailures,lifted_weight_checks:weightsVerified,lifted_coordinate_checks:axesVerified,
    systems,rows:rowsTotal,unknowns:unknownsTotal,nullspace_equations_verified:kernelChecks,weight_combinations_enumerated:combinations,attaining_weight_checks:weightChecks,attaining_axis_checks:axisChecks};
}
console.log(JSON.stringify(run(),null,2));
