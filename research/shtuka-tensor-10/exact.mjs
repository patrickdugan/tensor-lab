// SHTUKA-TENSOR-10, Node >=18, no dependencies.
function run(){
  const ck=(b,m)=>{if(!b)throw Error(m)};
  const deg=a=>a===0n?-1:a.toString(2).length-1;
  const pm=(a,b)=>{let s=0n;while(b){if(b&1n)s^=a;b>>=1n;a<<=1n}return s};
  const par=a=>{let b=0;while(a){a&=a-1n;b^=1}return b};
  const pairMul=(a,b)=>{let p=pm(a[1],b[1]);return [pm(a[0],b[0])^pm(p,8n),pm(a[0],b[1])^pm(a[1],b[0])^p]};
  const pairAdd=(a,b)=>[a[0]^b[0],a[1]^b[1]];
  const eq=(a,b)=>a[0]===b[0]&&a[1]===b[1];
  const iz=a=>a[0]===0n&&a[1]===0n;
  const z=[0n,0n],one=[1n,0n],x=[2n,0n],y=[0n,1n];
  const sq=a=>pairMul(a,a),fourth=a=>sq(sq(a));
  const w=pairAdd(x,y),c=pairMul(x,y),w4=fourth(w),c4=fourth(c);
  const pole=a=>Math.max(a[0]?2*deg(a[0]):-Infinity,a[1]?2*deg(a[1])+3:-Infinity);
  const enc=a=>a.map(v=>"0x"+v.toString(16));
  const G=[[21n,62n],[1n,3n]];
  ck((pm(G[0][0],G[1][1])^pm(G[0][1],G[1][0]))===1n,"first two coordinates determinant");
  const H=[0,1].map(i=>{
    const a=[G[0][i],0n],b=[G[1][i],0n],d=pairAdd(pairMul(w4,a),pairMul(c4,b));
    ck(pole(d)<=10,"pullback basis pole order");
    return [a,b,d];
  });
  ck(H.every(v=>Math.max(...v.map(pole))===10),"basis heights");
  const weights=[fourth(x),fourth(y)].map(q=>H.map(h=>pairAdd(h[0],pairMul(h[1],q))));
  let equations=0,checks=0,allRoots=0,rootAxes=0,rootWeights=0;
  function compute(N){
    const n=1<<N,rows=[],piv=new Map();
    const coeff=(i,j)=>{let s=1n;for(let k=0;k<N;k++)s=pm(s,G[(i>>k)&1][(j>>k)&1]);return s};
    for(let i=0;i<n;i++){
      const pol=Array.from({length:n},(_,j)=>coeff(i,j));
      for(let h=0;h<=5*N;h++)if(h%4){
        let r=0n;for(let j=0;j<n;j++)if((pol[j]>>BigInt(h))&1n)r|=1n<<BigInt(j);
        if(!r)continue;rows.push(r);
        while(r){const p=deg(r);if(!piv.has(p)){piv.set(p,r);break;}r^=piv.get(p);}
      }
    }
    const ps=[...piv.keys()].sort((a,b)=>a-b),bs=[];
    for(let i=0;i<n;i++)if(!piv.has(i)){
      let a=1n<<BigInt(i);for(const p of ps)if(par(a&piv.get(p)))a|=1n<<BigInt(p);bs.push(a);
    }
    for(const a of bs)for(const b of rows){ck(!par(a&b),"nullspace");checks++;}
    equations+=rows.length;
    const bweights=Array.from({length:n},(_,l)=>{
      const vals=Array.from({length:n},(_,j)=>{
        let a=one;for(let k=0;k<N;k++)a=pairMul(a,weights[(l>>k)&1][(j>>k)&1]);return a
      });
      return bs.map(b=>vals.reduce((s,x,j)=>(b>>BigInt(j))&1n?pairAdd(s,x):s,z));
    });
    const forced=bweights.map((a,i)=>a.every(iz)?i:-1).filter(i=>i>=0);
    let tested=0,found=null;
    for(let j=0;j<bs.length;j++){
      tested++;if(bweights.every(ws=>!iz(ws[j]))){found=bs[j];break;}
    }
    const result={N,variables:n,rank:piv.size,dimension:bs.length,rows:rows.length,forced_zero_labels:forced,
      tested_basis_vectors:tested,witness:found===null?null:"0x"+found.toString(16)};
    if(N===2){ck(forced.includes(0)&&forced.includes(3)&&found===null,"N2 alternating control");return result;}
    ck(found!==null,"full-weight Frobenius descent witness");
    const terms=Array.from({length:n},(_,i)=>i).filter(i=>((found>>BigInt(i))&1n)!==0n);
    const rootPoly=a=>{
      let r=0n;for(let i=0;i<=deg(a);i++)if((a>>BigInt(i))&1n){
        ck(i%4===0,"not a fourth power");r|=1n<<BigInt(i/4);
      }return r;
    };
    const root=a=>{
      // y^4 = y+x^3+x^6, hence a0+a1*y =
      // (a0+a1*(x^3+x^6))+a1*y^4.
      const b=[rootPoly(a[0]^pm(a[1],72n)),rootPoly(a[1])];
      ck(eq(fourth(b),a),"exact fourth-root check");allRoots++;return b;
    };
    const T=Array.from({length:3**N},(_,i)=>{
      const coords=Array.from({length:N},(_,k)=>Math.floor(i/3**k)%3);
      const p=terms.reduce((s,j)=>{
        let a=one;for(let k=0;k<N;k++)a=pairMul(a,H[(j>>k)&1][coords[k]]);
        return pairAdd(s,a);
      },z);
      return root(p);
    });
    ck(Math.max(...T.map(pole))===5*N/2,"attainer exact pole height");
    for(let axis=0;axis<N;axis++){
      const step=3**axis;
      for(let pos=0;pos<T.length;pos++)if(Math.floor(pos/step)%3===0){
        ck(eq(pairAdd(pairMul(w,T[pos]),pairMul(c,T[pos+step])),T[pos+2*step]),"direct root plane relation");rootAxes++;
      }
    }
    const firstRow=Array.from({length:n},(_,i)=>{
      let pos=0;for(let k=0;k<N;k++)if((i>>k)&1)pos+=3**k;return T[pos];
    });
    ck(firstRow.every(a=>a[1]===0n),"first-row roots in F2[x]");
    const directWeights=Array.from({length:n},(_,l)=>{
      const a=firstRow.reduce((s,a,i)=>{
        for(let k=0;k<N;k++)if((i>>k)&1)a=pairMul(a,(l>>k)&1?y:x);
        return pairAdd(s,a);
      },z);
      ck(!iz(a),"root full weight");
      const b=terms.reduce((s,j)=>{
        let a=one;for(let k=0;k<N;k++)a=pairMul(a,weights[(l>>k)&1][(j>>k)&1]);return pairAdd(s,a);
      },z);
      ck(eq(fourth(a),b),"independent weight lift");rootWeights++;return a;
    });
    return {...result,selected_terms:terms,coordinate_count:T.length,exact_height:5*N/2,
      first_row_root_polynomials:firstRow.map(a=>"0x"+a[0].toString(16)),
      root_weights:directWeights.map(enc),root_coordinates:T.map(enc)};
  }
  const cases=[2,4,6].map(compute);
  ck(cases[2].witness==="0x116160016000001","stable N6 receipt");
  return {status:"PASS",field:"F2[x,y]/(y^2+y+x^3)",encoding:"polynomial bit i = coefficient of x^i; pair is A(x)+B(x)y",
    frobenius4_basis:H.map(v=>v.map(enc)),basis_pole_orders:H.map(v=>v.map(pole)),basis_minor:"0x1",
    cases,equations,nullspace_checks:checks,fourth_root_checks:allRoots,root_axis_checks:rootAxes,root_weight_checks:rootWeights};
}
console.log(JSON.stringify(run(),null,2));
