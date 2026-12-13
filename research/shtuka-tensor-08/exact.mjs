// SHTUKA-TENSOR-08, Node >=18, no dependencies.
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
  // y^2+y=x^3. Elements are reduced pairs in F4(x).
  const Q=(a,b=z)=>[a,b],zero=Q(z),one=Q(o),x=Q(s),y=Q(z,o),yp=Q(o,o);
  const eq=(a,b)=>re(a[0],b[0])&&re(a[1],b[1]),iz=a=>eq(a,zero);
  const add=(a,b)=>Q(ra(a[0],b[0]),ra(a[1],b[1]));
  const mul=(a,b)=>{const c=rm(a[1],b[1]);return Q(ra(rm(a[0],b[0]),rm(c,R(64n))),ra(ra(rm(a[0],b[1]),rm(a[1],b[0])),c))};
  const inv=a=>{const c=Q(ra(a[0],a[1]),a[1]),n=mul(a,c);ck(re(n[1],z)&&n[0][0],"nonzero norm");return Q(rm(c[0],ri(n[0])),rm(c[1],ri(n[0])))};
  const pow=(a,k)=>{if(k<0)return pow(inv(a),-k);let r=one;while(k-- >0)r=mul(r,a);return r};
  const C=a=>Q(R(BigInt(a)));
  const enc=a=>a.map(r=>r.map(x=>x.toString(16)).join("/")).join(",");
  const fc=p=>{let a=0n;for(let j=0;j<=deg(p);j++)a|=BigInt(fm(co(p,j),co(p,j)))<<BigInt(2*j);return a};
  const conj=a=>a.map(r=>r.map(fc));
  const u=x,v=add(one,mul(y,pow(x,-2))),w=add(u,v),c=mul(u,v);
  const points=[null];for(let a=0;a<4;a++)for(let b=0;b<4;b++)if((fm(b,b)^b)===fm(fm(a,a),a))points.push([a,b]);
  ck(points.length===9&&points.filter(a=>a===null||a.every(b=>b<2)).length===3,"point enumeration");
  // Translation by a rational point of E. x_R,y_R are pullbacks by
  // addition of R, so their only poles are of orders 2 and 3 at -R.
  const translated=P=>{
    if(P===null)return [x,y];
    const l=mul(add(y,C(P[1])),inv(add(x,C(P[0]))));
    const xx=add(add(x,C(P[0])),pow(l,2));
    const yy=add(add(mul(l,add(xx,C(P[0]))),C(P[1])),one);
    ck(eq(add(mul(yy,yy),yy),pow(xx,3)),"translated curve relation");
    return [xx,yy];
  };
  const trans=[null,[0,0],[0,1]].map(translated);
  ck(eq(trans[1][0],mul(y,pow(x,-2)))&&eq(trans[2][0],mul(yp,pow(x,-2))),"rational translations");
  function mon(h,xx=x,yy=y){
    const out=[];for(let j=0;j<=1;j++)for(let i=0;2*i+3*j<=h;i++)out.push(mul(pow(xx,i),pow(yy,j)));
    return out;
  }
  // For h=2,4 the three classes hO,hP,hQ are distinct.
  // For h=3,6 use hO,(h-1)O+Q,(h-1)O+P.
  function bases(h){
    if(h%3===0)return [mon(h),[...mon(h-1),mul(y,inv(x))],[...mon(h-1),mul(yp,inv(x))]];
    return trans.map(([xx,yy])=>mon(h,xx,yy));
  }
  const basisNames=h=>h%3===0?[`${h}O`,`${h-1}O+Q`,`${h-1}O+P`]:[`${h}O`,`${h}Q`,`${h}P`];
  const bit=(a,i)=>Number((a>>BigInt(i))&1n);
  const parity=a=>{let p=0;while(a){a&=a-1n;p^=1}return p};
  let systems=0,rowsTotal=0,unknownsTotal=0,kernelChecks=0,weightChecks=0,axisChecks=0,combinations=0;
  function solve(U,V,N,B){
    const W=add(U,V),CC=mul(U,V),r=[W,CC,one],m=B.length,n=3**N;
    ck(m>=2&&B.every(a=>eq(a,conj(a))),"F2 basis");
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
      raw_fiber_rows:raw.map(a=>a.toString(16)),pivot_columns:ps};
  }
  const main=[];
  for(const [N,h] of [[1,2],[1,3],[2,4],[3,6]]){
    const rs=bases(h).map((B,i)=>({divisor:basisNames(h)[i],basis:B.map(enc),...solve(u,v,N,B)}));
    ck(h===2?rs.every(r=>r.nullity===0):rs.some(r=>r.witness!==null),"main Riemann-Roch certificate");
    main.push({N,h,systems:rs});
  }
  // Explicit splitting certificate over F4: R=(alpha,alpha+1).
  const RP=[2,3],RQ=[3,2];
  const f=translated(RP)[0],fp=translated(RQ)[0];
  ck(eq(conj(f),fp),"conjugate translates");
  const l=[add(C(2),mul(C(3),f)),C(3),one],lp=l.map(conj);
  ck(eq(lp[0],add(C(3),mul(C(2),fp))),"conjugate splitting vector");
  for(const L of [l,lp]){
    ck(iz(add(add(mul(w,L[0]),mul(c,L[1])),L[2])),"F4 plane relation");
    ck([u,v].every(r=>!iz(add(L[0],mul(L[1],r)))),"F4 full nonzero weights");
  }
  // d-coordinate 1, b-coordinate alpha+1 vs alpha; minor equals 1.
  ck(eq(add(mul(l[1],lp[2]),mul(l[2],lp[1])),one),"independent splitting lines");
  // Verify normal-row local pole orders using a fail-closed formal series.
  const H=64,mask=(1n<<BigInt(2*H))-1n;
  let series=0n;for(let j=3;j<H;j*=2)series|=1n<<BigInt(2*j);
  ck(((series^pm(series,series)^64n)&mask)===0n,"elliptic local expansion");
  const lead=a=>{ck(a!==0n,"unresolved local valuation");let k=0;while(!(a&3n)){a>>=2n;k++;}return k};
  const val=(a,p)=>{
    if(iz(a))return Infinity;
    const den=pm(a[0][1],a[1][1]),aa=pm(a[0][0],a[1][1]),bb=pm(a[1][0],a[0][1]);
    if(p==="O")return 2*deg(den)-Math.max(aa?2*deg(aa):-Infinity,bb?2*deg(bb)+3:-Infinity);
    return lead((aa^pm(bb,series^(p==="Q"?1n:0n)))&mask)-lead(den);
  };
  const poleOrders=Object.fromEntries(["P","Q","O"].map(p=>[p,[val(w,p),val(c,p),0]]));
  ck(poleOrders.Q[0]===-2&&poleOrders.Q[1]===-1&&poleOrders.O[0]===-2&&poleOrders.O[1]===-2&&poleOrders.P.every(a=>a>=0),"normal divisor");
  ck([w,c].every(a=>a.every(r=>r[1]===1n||lc(r[1])===1&&r[1]===1n<<BigInt(2*deg(r[1])))),"normal denominator support");
  // Survey of degree-two rational functions over F2. All 18 functions
  // are PGL2(F2)-transforms of the three degree-two pencils.
  const mobius=f=>[f,add(f,one),inv(f),inv(add(f,one)),mul(f,inv(add(f,one))),mul(add(f,one),inv(f))];
  const fs=trans.flatMap(([f])=>mobius(f));
  ck(new Set(fs.map(enc)).size===18,"distinct pencil functions");
  let pairs=0,lowFeasible=0,lowEmpty=0,lowNonemptySingular=0,oneHeight3=0,twoHeight4=0;
  const examples=[];
  for(let i=0;i<fs.length;i++)for(let j=i+1;j<fs.length;j++){
    const U=fs[i],V=fs[j],low=bases(2).map(B=>solve(U,V,1,B));pairs++;
    if(low.some(r=>r.witness!==null)){lowFeasible++;continue;}
    if(low.every(r=>r.nullity===0))lowEmpty++;else lowNonemptySingular++;
    const b1=bases(3).map(B=>solve(U,V,1,B));
    const b2=bases(4).map(B=>solve(U,V,2,B));
    if(b1.some(r=>r.witness!==null))oneHeight3++;
    if(b2.some(r=>r.witness!==null))twoHeight4++;
    examples.push({i,j,u:enc(U),v:enc(V),degree2_nullities:low.map(r=>r.nullity),
      degree3_witness:b1.map(r=>r.witness),power2_degree4_witness:b2.map(r=>r.witness)});
  }
  const summary={rational_functions:fs.length,unordered_pairs:pairs,height_le_2_feasible:lowFeasible,
    height_le_2_infeasible:lowEmpty+lowNonemptySingular,all_degree2_kernels_zero:lowEmpty,
    nonzero_but_singular_degree2_kernels:lowNonemptySingular,
    degree3_attainers_among_infeasible:oneHeight3,power2_degree4_attainers_among_infeasible:twoHeight4};
  return {status:"PASS",field:"F2(E), E:y^2+y=x^3; splitting checked over F4(E)",encoding:"two bits per GF4 coefficient, low degree first; rational a(x)+b(x)y encoded as hex numerator/denominator pairs",
    main,splitting:{points:[RP,RQ],translated_x:[enc(f),enc(fp)],lines:[l.map(enc),lp.map(enc)],normal_orders:poleOrders,normal_pole_degree:4,independence_minor:1},
    survey:summary,survey_infeasible_cases:examples,systems,rows:rowsTotal,unknowns:unknownsTotal,
    nullspace_equations_verified:kernelChecks,weight_combinations_enumerated:combinations,attaining_weight_checks:weightChecks,attaining_axis_checks:axisChecks};
}
console.log(JSON.stringify(run(),null,2));
