// SHTUKA-TENSOR-09, Node >=18, no dependencies.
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
      raw_fiber_rows:raw.map(a=>a.toString(16)),pivot_columns:ps,nullspace_basis:out.map(a=>a.toString(16)),nullspace_weight_zero_labels:weights.map(ws=>ws.map((w,i)=>iz(w)?i:-1).filter(i=>i>=0))};
  }

  // Geometrically stable odd-degree example u=x,v=y.
  const stable=[];
  for(const [N,h,all] of [[1,3,false],[2,5,true],[2,6,false],[3,8,false],[4,10,false]]){
    const bs=bases(h),rs=(all?bs:bs.slice(0,1)).map((B,i)=>({divisor:basisNames(h)[i],basis:B.map(enc),...solve(x,y,N,B)}));
    if(N===2&&h===5){
      ck(rs[0].nullity===1&&rs[0].full_weight_solutions===0&&rs.slice(1).every(r=>r.nullity===0),"B2 height five excluded");
      const a=rs[0].nullspace_weight_zero_labels[0];ck(a.includes(0)&&a.includes(3),"alternating same-label zeros");
      // Match the one-dimensional kernel to the independent alternating
      // expression in the two plane generators (1,0,w),(0,1,c).
      const W=add(x,y),cc=mul(x,y),a0=[zero,one,cc,one,zero,W,cc,W,zero];
      const bits=BigInt("0x"+rs[0].nullspace_basis[0]),B=bs[0],m=B.length;
      const cs=Array.from({length:9},(_,i)=>B.reduce((z,b,j)=>bit(bits,i*m+j)?add(z,b):z,zero));
      ck(cs.every((z,i)=>eq(z,a0[i])),"alternating kernel identity");
    }else ck(rs[0].witness!==null,"attaining stable example witness");
    stable.push({N,h,systems:rs});
  }
  const W=add(x,y),CC=mul(x,y),U=pow(x,2),V=pow(y,2);
  const fline=[add(add(one,x),pow(x,2)),one,add(pow(x,2),mul(add(one,x),y))];
  ck(iz(add(add(mul(add(U,V),fline[0]),mul(mul(U,V),fline[1])),fline[2])),"explicit Frobenius pullback line");
  ck(fline[1]===one&&fline.every(a=>a.every(q=>q[1]===1n)),"constant primitive coordinate, no finite poles");
  const poleO=a=>iz(a)?-Infinity:Math.max(a[0][0]?2*deg(a[0][0]):-Infinity,a[1][0]?2*deg(a[1][0])+3:-Infinity);
  ck(poleO(fline[2])===5&&Math.max(...fline.map(poleO))===5,"pullback line degree minus five");
  ck(Math.max(poleO(W),poleO(CC),0)===5&&[W,CC].every(a=>a.every(q=>q[1]===1n)),"normal degree five");
  // Degree 2 line searches over all nine rational points of E(F4).
  let gfSystems=0,gfRows=0,gfNullChecks=0;
  function splitAt(U,V,P){
    const f=translated(P)[0],W=add(U,V),cc=mul(U,V),terms=[W,mul(W,f),cc,mul(cc,f),one,f],raw=[];
    for(let j=0;j<2;j++){
      const den=terms.reduce((a,b)=>lcm(a,b[j][1]),1n),ps=terms.map(a=>pm(a[j][0],div(den,a[j][1])));
      for(let k=0;k<=Math.max(...ps.map(deg));k++){const row=ps.map(a=>co(a,k));if(row.some(Boolean))raw.push(row);}
    }
    const A=raw.map(a=>a.slice()),pivot=[];
    for(let j=0;j<6&&pivot.length<A.length;j++){
      let k=pivot.length;while(k<A.length&&!A[k][j])k++;if(k===A.length)continue;
      let h=pivot.length;[A[h],A[k]]=[A[k],A[h]];const m=fi(A[h][j]);A[h]=A[h].map(b=>fm(m,b));
      for(let i=0;i<A.length;i++)if(i!==h){const m=A[i][j];A[i]=A[i].map((b,l)=>b^fm(m,A[h][l]));}pivot.push(j);
    }
    const lines=[];
    for(let j=0;j<6;j++)if(!pivot.includes(j)){
      const a=Array(6).fill(0);a[j]=1;for(let i=0;i<pivot.length;i++)a[pivot[i]]=A[i][j];
      for(const row of raw){ck(!row.reduce((s,b,i)=>s^fm(b,a[i]),0),"GF4 nullspace");gfNullChecks++;}
      const vec=[0,1,2].map(i=>add(C(a[2*i]),mul(C(a[2*i+1]),f)));
      ck(iz(add(add(mul(W,vec[0]),mul(cc,vec[1])),vec[2])),"split relation");
      lines.push({P,a,vec,full:[U,V].every(z=>!iz(add(vec[0],mul(vec[1],z))))});
    }
    gfSystems++;gfRows+=raw.length;
    return lines;
  }
  const mobius=f=>[f,add(f,one),inv(f),inv(add(f,one)),mul(f,inv(add(f,one))),mul(add(f,one),inv(f))];
  const fs=trans.flatMap(([f])=>mobius(f)),survey=[];
  let lowFeasible=0;
  for(let i=0;i<fs.length;i++)for(let j=i+1;j<fs.length;j++){
    const U=fs[i],V=fs[j],lo=bases(2).map(B=>solve(U,V,1,B));
    if(lo.some(r=>r.witness!==null)){lowFeasible++;continue;}
    ck(lo.every(r=>r.nullity===0),"all degree two kernels trivial");
    const lines=points.flatMap(P=>splitAt(U,V,P));let pair=null;
    outer:for(const a of lines)for(const b of lines)for(let i=0;i<3;i++)for(let j=i+1;j<3;j++){
      const minor=add(mul(a.vec[i],b.vec[j]),mul(a.vec[j],b.vec[i]));
      if(!iz(minor)){pair={a,b,i,j,minor};break outer;}
    }
    ck(pair!==null&&pair.a.full&&pair.b.full,"two full-weight independent splitting lines");
    // Certificate that the two degree-two lines are exchanged by
    // coefficient Frobenius (generic lines, not a normalization choice).
    ck([0,1,2].every(i=>[0,1,2].every(j=>iz(add(mul(conj(pair.a.vec[i]),pair.b.vec[j]),mul(conj(pair.a.vec[j]),pair.b.vec[i]))))),"conjugate lines");
    const powers=[];
    for(const [N,h] of [[1,3],[2,4],[3,6]]){
      let found=null;
      for(let k=0;k<3;k++){
        const B=bases(h)[k],r=solve(U,V,N,B);
        if(r.witness!==null){found={N,h,divisor:basisNames(h)[k],basis:B.map(enc),...r};break;}
      }
      ck(found!==null,"attaining survey witness");
      powers.push(found);
    }
    survey.push({i,j,u:enc(U),v:enc(V),degree2_kernels:lo.map(r=>({rank:r.rank,unknowns:r.unknowns,rows:r.raw_fiber_rows})),
      split:{a:{point:pair.a.P,coefficients:pair.a.a,coordinates:pair.a.vec.map(enc)},b:{point:pair.b.P,coefficients:pair.b.a,coordinates:pair.b.vec.map(enc)},minor_indices:[pair.i,pair.j],minor:enc(pair.minor)},powers});
  }
  ck(survey.length===36&&lowFeasible===117,"survey partition");

  // Multi-site exact-cost obstruction on P1. Work in the subfield F2(x)
  // of the same function field engine, but all valuations below are for
  // the rational function field, not the elliptic extension.
  const ru=x,rv=mul(x,inv(add(x,one))),rw=add(ru,rv),rc=mul(ru,rv);
  ck(eq(rw,rc),"constant complement equation");
  const H=[[one,one],[zero,one]],M=[[one,zero],[rw,one]],Z=[[one,one],[ru,rv]],J=[[zero,one],[one,zero]];
  const mat=(m,n,f)=>Array.from({length:m},(_,i)=>Array.from({length:n},(_,j)=>f(i,j)));
  const mm=(A,B)=>mat(A.length,B[0].length,(i,j)=>A[i].reduce((s,a,k)=>add(s,mul(a,B[k][j])),zero));
  const equalMat=(A,B)=>A.every((row,i)=>row.every((a,j)=>eq(a,B[i][j])));
  const weights=[add(one,ru),add(one,rv)];
  ck(weights.every(w=>!iz(w))&&equalMat(mm(H,Z),mm(mm(Z,J),[[weights[0],zero],[zero,weights[1]]])),"constant weighted complement");
  ck(equalMat(mm(M,Z),mm(Z,J)),"unweighted complement");
  ck(eq(weights[0],add(x,one))&&eq(weights[1],inv(add(x,one))),"nonconstant reciprocal term weights");
  const rVal=(a,p)=>{
    ck(re(a[1],z),"rational subfield");
    if(iz(a))return Infinity;
    const [n,d]=a[0];
    if(p===null)return deg(d)-deg(n);
    const ord=f=>{let k=0;while(!qr(f,p)[1]){f=div(f,p);k++;}return k;};
    return ord(n)-ord(d);
  };
  const content=(v,p)=>Math.min(...v.map(a=>rVal(a,p)));
  // These functions have no support outside 0,1,infinity; the upper
  // witness shear has projective height two. Check all term-content
  // inequalities in the all-u/all-v source labels for bounded powers.
  const ps=[4n,5n,null],contents=ps.map(p=>({place:p===null?"infinity":p===4n?"0":"1",u:content([one,ru],p),v:content([one,rv],p),M:content(M.flat(),p),H:content(H.flat(),p)}));
  ck(JSON.stringify(contents.map(r=>[r.u,r.v,r.M,r.H]))===JSON.stringify([[0,0,0,0],[0,-1,-1,0],[-1,0,-1,0]]),"rational place contents");
  let multisiteChecks=0;const multisite=[];
  for(let ell=3;ell<=8;ell++)for(let k=1;k<ell;k++)for(const N of [1,2,3,4,8,16,64]){
    const m=Math.min(k,ell-k),a=[];
    for(let j=0;j<=N;j++){
      const d1=(ell-k)*j+k*(N-j),dInf=(ell-k)*(N-j)+k*j;
      ck(d1>=m*N&&dInf>=m*N,"all-equal-label place bound");a.push([d1,dInf]);multisiteChecks+=2;
    }
    ck(Math.min(...a.map(v=>v[0]))===m*N&&Math.min(...a.map(v=>v[1]))===m*N,"sharp local label bound");
    multisite.push({ell,k,N,weighted_complement:0,local_sum:2*m*N,global_height:2*m*N});
  }
  return {status:"PASS",field:"F2(E), E:y^2+y=x^3; constant extension F4; separate P1 weight-product control",encoding:"two bits per GF4 coefficient, low degree first; rational a(x)+b(x)y encoded as hex numerator/denominator pairs",
    stable:{u:enc(x),v:enc(y),normal_pole_degree:5,frobenius_line:fline.map(enc),pullback_line_height:5,systems:stable,
      proved_costs:{B1:3,B2:6,B3:8,B4:10,regularized:"5/2"}},
    survey:{degree_two_pairs:153,lowFeasible,strict_cases:survey.length,exact_all_power_cases:survey.length,cases:survey},
    multisite:{u:enc(ru),v:enc(rv),contents,checks:multisiteChecks,cases:multisite},
    systems,rows:rowsTotal,unknowns:unknownsTotal,nullspace_equations_verified:kernelChecks,weight_combinations_enumerated:combinations,attaining_weight_checks:weightChecks,attaining_axis_checks:axisChecks,gfSystems,gfRows,gfNullChecks};
}
console.log(JSON.stringify(run(),null,2));
