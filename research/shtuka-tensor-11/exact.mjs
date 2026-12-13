// SHTUKA-TENSOR-11, Node >=18, no dependencies.
function run(){
  const ck=(b,m)=>{if(!b)throw Error(m)};
  const deg=a=>a===0n?-1:a.toString(2).length-1;
  const pm=(a,b)=>{let s=0n;while(b){if(b&1n)s^=a;b>>=1n;a<<=1n}return s};
  const bit=(a,i)=>Boolean((a>>BigInt(i))&1n);
  const bitmask=i=>1n<<BigInt(i);
  const parity=a=>{let b=0;while(a){a&=a-1n;b^=1;}return b};
  const pop=i=>{let n=0;while(i){i&=i-1;n++;}return n};
  const rank=vs=>{const p=new Map();for(let a of vs)while(a){const i=deg(a),b=p.get(i);if(b===undefined){p.set(i,a);break;}a^=b;}return p.size};
  const rowInsert=(p,a)=>{while(a){const i=deg(a),b=p.get(i);if(b===undefined){p.set(i,a);return;}a^=b;}};
  const same=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
  const G=[[21n,62n],[1n,3n]];
  ck((pm(G[0][0],G[1][1])^pm(G[0][1],G[1][0]))===1n,"G determinant");
  // Hasse expansion in epsilon modulo epsilon^4, coefficients in F2[x].
  const ea=(a,b)=>a.map((v,i)=>v^b[i]);
  const em=(a,b)=>{const r=[0n,0n,0n,0n];for(let i=0;i<4;i++)for(let j=0;i+j<4;j++)r[i+j]^=pm(a[i],b[j]);return r};
  const ec=a=>[a,0n,0n,0n];
  const eps=[0n,1n,0n,0n],xe=[2n,1n,0n,0n];
  const ePow=(a,n)=>{let p=ec(1n);for(let i=0;i<n;i++)p=em(p,a);return p};
  const sub=p=>{let r=ec(0n);for(let i=0;i<=deg(p);i++)if(bit(p,i))r=ea(r,ePow(xe,i));return r};
  const Gi=[[G[1][1],G[0][1]],[G[1][0],G[0][0]]];
  const H=Array.from({length:2},(_,i)=>Array.from({length:2},(_,j)=>ea(em(ec(Gi[i][0]),sub(G[0][j])),em(ec(Gi[i][1]),sub(G[1][j])))));
  // r=x+1. H=I+eps X+eps²(Y+rI+r²X)+eps³(D+rX).
  const rr=3n,rr2=pm(rr,rr);
  const expected=[[[1n,0n,rr,0n],[0n,1n,rr2,rr]],[[0n,0n,1n,0n],[1n,0n,rr,1n]]];
  ck(H.every((row,i)=>row.every((a,j)=>a.every((c,k)=>c===expected[i][j][k]))),"Hasse matrix exact substitution");
  const masks=N=>{
    const n=1<<N;
    const X=[],Y=[],Q=[],R=[],B=[];
    for(let s=0;s<n;s++){
      let x=0n,y=0n,q=0n,r=0n;
      for(let i=0;i<N;i++){
        if(s&(1<<i)){
          x^=bitmask(s^(1<<i));
          for(let j=i+1;j<N;j++)if(s&(1<<j)){
            q^=bitmask(s^(1<<i)^(1<<j));
            for(let k=j+1;k<N;k++)if(s&(1<<k))r^=bitmask(s^(1<<i)^(1<<j)^(1<<k));
          }
        }else y^=bitmask(s^(1<<i));
      }
      X.push(x);Y.push(y);Q.push(q);R.push(r);B.push(y^q);
    }return {X,Y,Q,R,B};
  };
  const apply=(cols,mask)=>{let a=0n;while(mask){const lb=mask&(-mask),i=deg(lb);a^=cols[i];mask^=lb;}return a};
  // Compare each entry of the tensor Hasse expansion to the closed
  // operator formula, for both odd and even N.
  let hasseChecks=0;
  const hasse=[];
  for(let N=1;N<=5;N++){
    const n=1<<N,{X,Y,Q,R,B}=masks(N);
    for(let j=0;j<n;j++){
      const xy=apply(X,Y[j]),odd=N%2;
      for(let i=0;i<n;i++){
        let h=ec(1n);for(let k=0;k<N;k++)h=em(h,H[(i>>k)&1][(j>>k)&1]);
        const delta=i===j,xx=bit(X[j],i);
        const e=[delta?1n:0n,xx?1n:0n,(bit(B[j],i)?1n:0n)^(odd&&delta?rr:0n)^(xx?rr2:0n),
          (bit(xy^R[j],i)?1n:0n)^(odd&&delta?1n:0n)^(odd&&xx?rr:0n)];
        ck(h.every((c,k)=>c===e[k]),"tensor Hasse coefficient identity");hasseChecks+=4;
      }
    }
    hasse.push({N,entries:n*n,coefficients:4*n*n});
  }
  // Direct polynomial constraints: G(x)^tensor N e has no coefficient
  // outside the degrees divisible by four. This is independent of Hasse.
  const direct=[];
  let directRows=0,directReductionChecks=0;
  for(let N=1;N<=8;N++){
    const n=1<<N,{B}=masks(N),P=new Map(),rows=[];
    for(let i=0;i<n;i++){
      const ps=Array.from({length:n},(_,j)=>{let a=1n;for(let k=0;k<N;k++)a=pm(a,G[(i>>k)&1][(j>>k)&1]);return a;});
      for(let d=0;d<=5*N;d++)if(d%4){
        let a=0n;for(let j=0;j<n;j++)if(bit(ps[j],d))a|=bitmask(j);
        if(a){rows.push(a);rowInsert(P,a);}
      }
    }
    let Bsame=null;
    if(N%2===0){
      const BP=new Map();
      for(let i=0;i<n;i++){
        let row=0n;for(let j=0;j<n;j++)if(bit(B[j],i))row|=bitmask(j);
        rowInsert(BP,row);
      }
      const contain=(p,a)=>{while(a){const v=p.get(deg(a));if(v===undefined)return false;a^=v;}return true;};
      ck(BP.size===P.size&&[...P.values()].every(a=>contain(BP,a))&&[...BP.values()].every(a=>contain(P,a)),"identical equation row spaces");
      Bsame=true;directReductionChecks+=P.size+BP.size;
    }
    const dim=n-P.size,expectedDim=N%2?0:2**(N-2);
    ck(dim===expectedDim,"direct nullity");
    directRows+=rows.length;direct.push({N,variables:n,nonzero_rows:rows.length,rank:P.size,dimension:dim,same_row_space_as_B:Bsame});
  }
  // Verify all operator powers, contraction, rank formulas, and pair
  // coproduct on explicit binary basis vectors. No need to enumerate
  // the coefficients of the exponentially larger polynomial matrices.
  let operatorChecks=0,coproductChecks=0;
  const even=[];
  for(let N=2;N<=12;N+=2){
    const n=1<<N,{X,Y,Q,R,B}=masks(N),B2=[],B3=[];
    for(let j=0;j<n;j++){
      const bb=apply(B,B[j]);ck(bb===X[j],"B²=X");
      ck(apply(X,X[j])===0n,"X²=0");
      // Y_1 raises the first bit if it is zero.
      const xy=(j&1)?0n:X[j|1];
      let yx=0n,a=X[j];while(a){const lb=a&(-a),i=deg(lb);if(!(i&1))yx^=bitmask(i|1);a^=lb;}
      ck((xy^yx)===bitmask(j),"contracting homotopy");
      ck(apply(X,Q[j])===R[j],"XQ=X^[3]");
      const bbb=apply(B,bb);ck(apply(B,bbb)===0n,"B^4=0");
      B2.push(bb);B3.push(bbb);operatorChecks+=5;
    }
    const ranks=[rank(B),rank(B2),rank(B3)];
    const d=n/4;ck(same(ranks,[3*d,2*d,d]),"rank formula");
    even.push({N,variables:n,rank_B:ranks[0],rank_B2:ranks[1],rank_B3:ranks[2],dimension:n-ranks[0],size_four_blocks:d});
    if(N>2){
      const a=masks(N-2),b=masks(2),low=1<<(N-2);
      const embed=(m,j)=>m<<BigInt(j*low);
      const tensorMask=(m,k)=>{let out=0n;while(k){const lb=k&(-k),i=deg(lb);out^=embed(m,i);k^=lb;}return out;};
      for(let j=0;j<n;j++){
        const i=j%low,k=Math.floor(j/low);
        const rhs=embed(a.B[i],k)^tensorMask(bitmask(i),b.B[k])^tensorMask(a.X[i],b.X[k]);
        ck(rhs===B[j],"block coproduct");coproductChecks++;
      }
    }
  }
  // Independently check the finite rank arithmetic for every Jordan
  // multiplicity tuple up to a moderate cap. This is not the all-N proof.
  let jordanChecks=0;for(let a=0;a<=12;a++)for(let b=0;b<=12;b++)for(let c=0;c<=12;c++)for(let d=0;d<=12;d++){
    const n=a+2*b+3*c+4*d,r2=c+2*d;
    if(2*r2===n){ck(a===0&&b===0&&c===0,"Jordan equality");jordanChecks++;}
  }
  return {status:"PASS",field:"F2",G:G.map(r=>r.map(a=>"0x"+a.toString(16))),Hasse_coefficients:H.map(r=>r.map(a=>a.map(c=>"0x"+c.toString(16)))),
    hasse,hasseChecks,direct,directRows,directReductionChecks,even,operatorChecks,coproductChecks,jordanChecks};
}
console.log(JSON.stringify(run(),null,2));
