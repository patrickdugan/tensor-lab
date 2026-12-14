// SHTUKA-TENSOR-13, Node >=18, no dependencies.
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


  // Direct RR coefficient checks independent of the End(S) decomposition.
  const u=x,v=y,w=add(x,y),c=mul(x,y),p=f[1];
  const a=add(add(pow(x,2),x),p),b=add(x,p),z1=add(y,p),e1=add(one,p),d=add(add(add(pow(x,2),one),y),p);
  const T=[[a,b,z1],[b,one,e1],[z1,e1,d]];
  ck(eq(add(a,pow(b,2)),inv(x)),"two-copy determinant 1/x");
  const E=[[b,a],[one,b]],I=[[one,zero],[zero,one]];
  const mm=(A,B)=>Array.from({length:A.length},(_,i)=>Array.from({length:B[0].length},(_,j)=>A[i].reduce((s,q,k)=>add(s,mul(q,B[k][j])),zero)));
  ck(mm(E,E).every((row,i)=>row.every((a,j)=>eq(a,mul(inv(x),I[i][j])))),"twisted endomorphism square");
  const cases=[],n4=[];
  const mDim=(N,h,i)=>h*2<5*N?0:h*2>5*N?2**N*(h-5*N/2):i<2?2**(N-2):0;
  for(const N of [1,2,3,4]){
    const hs=N===4?[10]:N===3?[7,8]:[Math.ceil(5*N/2)-1,Math.ceil(5*N/2),Math.ceil(5*N/2)+1];
    for(const h of hs){
      const bs=bases(h),rs=bs.map((B,i)=>({divisor:basisNames(h)[i],basis:B.map(enc),...solve(x,y,N,B)}));
      for(let i=0;i<4;i++){
        const d=mDim(N,h,i),full=d>0&&!(N===2&&h===5&&i===0);
        ck(rs[i].nullity===d,"section dimension theorem direct RR");
        ck(Boolean(rs[i].witness)===full,"full-weight availability direct RR");
      }
      cases.push({N,h,systems:rs.map(s=>({divisor:s.divisor,rank:s.rank,nullity:s.nullity,full_weight_solutions:s.full_weight_solutions,witness:s.witness,coordinate_masks:s.coordinate_masks,zero_labels:s.nullspace_weight_zero_labels}))});
      if(N===4)for(let i=0;i<2;i++)n4.push({divisor:rs[i].divisor,first_row:Array.from({length:16},(_,j)=>{
        let k=0;for(let site=0;site<4;site++)if((j>>site)&1)k+=3**site;
        return rs[i].coordinate_masks[k];
      }),basis:rs[i].basis,weights:rs[i].weights});
    }
  }
  const BB=bases(10)[1],receipt4=n4[1],fc4=receipt4.first_row.map(m=>BB.reduce((a,f,j)=>(m>>j)&1?add(a,f):a,zero));
  const dict=new Map();
  for(let m=0;m<1<<BB.length;m++)dict.set(enc(BB.reduce((a,f,j)=>(m>>j)&1?add(a,f):a,zero)),m);
  ck(dict.size===1<<BB.length,"RR basis independent");
  const C4=[];
  for(let j=0;j<81;j++){
    const digits=Array.from({length:4},(_,i)=>Math.floor(j/3**i)%3);
    let a=zero;
    for(let k=0;k<16;k++){
      let p=fc4[k],ok=true;
      for(let i=0;i<4;i++){
        const bit=(k>>i)&1;
        if(digits[i]===2)p=mul(p,bit?c:w);
        else if(digits[i]!==bit){ok=false;break;}
      }
      if(ok)a=add(a,p);
    }
    const m=dict.get(enc(a));ck(m!==undefined,"reconstructed coordinate outside RR span");
    C4.push(a);
    ck(m===cases.find(r=>r.N===4&&r.h===10).systems[1].coordinate_masks[j],"reconstruction vs direct solver");
  }
  const evaluate=(F,N,label)=>{
    let a=zero;for(let j=0;j<1<<N;j++){let p=F[j];for(let k=0;k<N;k++)if((j>>k)&1)p=mul(p,(label>>k)&1?v:u);a=add(a,p);}return a;
  };
  const twoblock=[a,b,b,one],fourblock=fc4;
  const kron=(A,B)=>B.flatMap(b=>A.map(a=>mul(a,b)));
  const fourO=kron(twoblock,twoblock).map(q=>mul(x,q));
  const sixO=kron(fourblock,twoblock).map(q=>mul(x,q));
  const sixP=kron(fourO,twoblock);
  let blockWeights=0;
  const blockChecks=[];
  for(const [name,F,N,tw] of [["N2P",twoblock,2,1],["N4O",fourO,4,0],["N4P",fourblock,4,1],["N6O",sixO,6,0],["N6P",sixP,6,1]]){
    let weights=[];for(let j=0;j<1<<N;j++){let a=evaluate(F,N,j);ck(!iz(a),"explicit all-weight block");weights.push(enc(a));blockWeights++;}
    blockChecks.push({name,N,twist:tw,nonzero:weights.length,weights});
  }
  // U is the regular representation of the cyclic group of order two.
  // The diagonal action on binary words is simultaneous bit flip.
  const moduleChecks=[];
  let orbitChecks=0;
  for(let m=1;m<=10;m++){
    const n=1<<m,M=n-1;
    let pairs=0;
    for(let j=0;j<n;j++){
      const k=M^j;ck(k!==j&&(M^k)===j,"free involution");
      if(j<k)pairs++;
      orbitChecks++;
    }
    let parity=[0,0];for(let j=0;j<n;j++){let b=j,k=0;while(b){k^=b&1;b>>=1;}parity[k]++;}
    ck(pairs===n/2&&parity[0]===n/2&&parity[1]===n/2,"regular module and Picard parity");
    moduleChecks.push({N:2*m,rank:4**m,unipotent_regular_copies:pairs,twist_multiplicities:parity,dimension_per_candidate_twist:pairs*parity[0]});
  }
  return {status:"PASS",field:"F2(E), E:y^2+xy=x^3+1",encoding:"two bits per GF4 coefficient, low degree first, rational A(x)+B(x)y as hexadecimal numerator/denominator pairs",
    theorem:"all integral slope dimensions 2^(N-2) in O,P for even N, 0 in Q,R; N2 O singular; all N>=4 even full in O,P",
    cases,compact_four_copy:n4,independent_reconstructed_coordinates:C4.length,twisted_endomorphism_square:"1/x",
    blockChecks,blockWeights,moduleChecks,orbitChecks,systems,rows:rowsTotal,unknowns:unknownsTotal,nullspace_equations_verified:kernelChecks,weight_combinations_enumerated:combinations,attaining_weight_checks:weightChecks,attaining_axis_checks:axisChecks};
}
console.log(JSON.stringify(run(),null,2));
