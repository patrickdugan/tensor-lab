// SHTUKA-TENSOR-01; exact finite-field checks; Node.js >= 18, no dependencies.
function run() {
  const check=(ok,msg)=>{if(!ok)throw Error(msg)};
  // F4 = F2[a]/(a^2+a+1); encoding 0,1,a,a+1 as 0,1,2,3.
  const mul=(a,b)=>{
    let s=0;
    while(b){if(b&1)s^=a;b>>=1;a<<=1;if(a&4)a^=7}
    return s;
  };
  const sq=a=>mul(a,a), inv=a=>{check(a!==0,"zero inverse");return sq(a)};
  const dot=(a,b)=>a.reduce((s,x,i)=>s^mul(x,b[i]),0);
  const rank=M=>{
    const A=M.map(r=>r.slice());let p=0;
    for(let j=0;j<A[0].length&&p<A.length;j++){
      let i=p;while(i<A.length&&A[i][j]===0)i++;
      if(i===A.length)continue;
      [A[p],A[i]]=[A[i],A[p]];
      const k=inv(A[p][j]);A[p]=A[p].map(x=>mul(x,k));
      for(i=0;i<A.length;i++)if(i!==p){
        const c=A[i][j];A[i]=A[i].map((x,l)=>x^mul(c,A[p][l]));
      }
      p++;
    }
    return p;
  };
  const mm=(A,B)=>A.map(row=>B[0].map((_,j)=>dot(row,B.map(r=>r[j]))));
  const det=A=>mul(A[0][0],A[1][1])^mul(A[0][1],A[1][0]);
  const mi=A=>{const d=inv(det(A));return [[A[1][1],A[0][1]],[A[1][0],A[0][0]]].map(r=>r.map(x=>mul(d,x)))};
  const tw=A=>A.map(r=>r.map(sq));
  const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
  for(let a=0;a<4;a++)for(let b=0;b<4;b++){
    check(sq(a^b)===(sq(a)^sq(b)),"Frobenius additivity");
    check(sq(mul(a,b))===mul(sq(a),sq(b)),"Frobenius multiplicativity");
  }
  const mats=Array.from({length:256},(_,n)=>[[n&3,(n>>2)&3],[(n>>4)&3,(n>>6)&3]]);
  const gl=mats.filter(A=>det(A)!==0);
  check(gl.length===180,"GL2 count");
  let gauges=0;
  for(const A of mats){
    const r=rank(A);
    check(rank(tw(A))===r,"matrix Frobenius rank");
    check((det(A)!==0)===(r===2),"det/rank");
    for(const G of gl){
      const H=mi(G);
      check(eq(mm(H,G),[[1,0],[0,1]]),"inverse");
      const B=mm(mm(H,A),tw(G));
      check(rank(B)===r,"twisted gauge rank");
      gauges++;
    }
  }
  // Exact tensor rank over F2 by breadth-first search in the additive group.
  // Every nonzero rank-one 2x2x2 tensor is one of these 27 generators.
  const vec=[[1,0],[0,1],[1,1]];
  const outer=(u,v,w)=>{
    const a=[];for(let i=0;i<2;i++)for(let j=0;j<2;j++)for(let k=0;k<2;k++)a.push(mul(mul(u[i],v[j]),w[k]));return a;
  };
  const pack=t=>t.reduce((s,x,i)=>s|(x<<i),0);
  const unpack=n=>Array.from({length:8},(_,i)=>(n>>i)&1);
  const generators=[...new Set(vec.flatMap(u=>vec.flatMap(v=>vec.map(w=>pack(outer(u,v,w))))))];
  check(generators.length===27,"rank-one generator count");
  const dist=Array(256).fill(-1), queue=[0];dist[0]=0;
  for(let head=0;head<queue.length;head++){
    const n=queue[head];for(const g of generators){const v=n^g;if(dist[v]<0){dist[v]=dist[n]+1;queue.push(v)}}
  }
  check(queue.length===256,"BFS coverage");
  const flatten=(T,m)=>{
    const rows=[[],[]];for(let i=0;i<2;i++)for(let j=0;j<2;j++)for(let k=0;k<2;k++)rows[[i,j,k][m]].push(T[4*i+2*j+k]);return rows;
  };
  // Independent binary elimination on packed rows; compare with F4 elimination.
  const binaryRank=M=>{
    const a=pack(M[0]),b=pack(M[1]);
    return a===0&&b===0?0:a===0||b===0||a===b?1:2;
  };
  const histogram={};let flattenings=0;
  for(let n=0;n<256;n++){
    const T=unpack(n);histogram[dist[n]]=(histogram[dist[n]]||0)+1;
    for(let m=0;m<3;m++){
      const M=flatten(T,m), r=binaryRank(M);
      check(rank(M)===r,"extension changes flattening rank");
      check(r<=dist[n],"flattening lower bound");
      flattenings++;
    }
  }
  // Multiplication tensor of F4 as a 2-dimensional F2-algebra.
  const T=[1,0,0,1,0,1,1,1];
  const n=pack(T);
  check(dist[n]===3,"binary multiplication rank");
  for(let i=0;i<2;i++)for(let j=0;j<2;j++){
    const z=mul(1<<i,1<<j);
    check(T[4*i+2*j]===(z&1)&&T[4*i+2*j+1]===(z>>1),"multiplication coordinates");
  }
  const s1=outer([1,2],[1,2],[3,1]),s2=outer([1,3],[1,3],[2,1]);
  check(eq(T,s1.map((x,i)=>x^s2[i])),"F4 two-term certificate");
  const ranks=[0,1,2].map(m=>rank(flatten(T,m)));
  check(Math.max(...ranks)===2,"F4 rank lower bound");
  // Minuscule example over F4[x], with base Frob fixing x.
  // j=diag(x,1), t=diag(x-1,1); at F4-valued points.
  const legs=mats.slice(0,4).map((_,x)=>{
    const j=[[x,0],[0,1]],t=[[x^1,0],[0,1]];
    const rj=rank(j),rt=rank(t);
    check(rj===(x===0?1:2)&&rt===(x===1?1:2),"leg defect");
    return {x,rank_j:rj,rank_t:rt};
  });
  // Two distinct roots on each degree-two leg over F5.
  const roots=f=>[0,1,2,3,4].filter(x=>((f(x)%5)+5)%5===0);
  const pole=roots(x=>x*(x-1)),zero=roots(x=>(x-2)*(x-3));
  check(eq(pole,[0,1])&&eq(zero,[2,3]),"degree-two legs");
  return {status:"PASS",matrix_frobenius_cases:mats.length,twisted_gauge_cases:gauges,
    binary_tensors:queue.length,binary_rank_histogram:histogram,flattening_extension_checks:flattenings,
    multiplication_tensor:{coordinates:T,flattening_ranks:ranks,rank_F2:dist[n],rank_F4:2,
      F4_terms:[s1,s2]},minuscule_fibers:legs,degree_two_leg_roots_F5:{pole,zero}};
}
console.log(JSON.stringify(run(), null, 2));
