// SHTUKA-TENSOR-15, Node >=18, no dependencies.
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


  // Explicit [2] pullback, expressed as the square of Verschiebung.
  const p=mul(yp,inv(x)),U=add(x,inv(x)),V=add(x,mul(add(p,one),U));
  const x2=pow(U,2),y2=pow(V,2);
  ck(eq(add(pow(V,2),mul(U,V)),add(pow(U,3),one)),"Verschiebung curve equation");
  const lambda=add(x,mul(y,inv(x)));
  ck(eq(lambda,pow(p,2)),"tangent slope");
  ck(eq(x2,add(pow(lambda,2),lambda))&&eq(y2,add(pow(x,2),mul(add(lambda,one),x2))),"doubling formula");
  const tauX=inv(x),tauY=add(add(mul(yp,pow(x,-2)),one),tauX);
  const tau=(g)=>{
    const evalP=P=>{let a=zero;for(let k=deg(P);k>=0;k--)a=add(mul(a,tauX),C(co(P,k)));return a;};
    const evalR=r=>mul(evalP(r[0]),inv(evalP(r[1])));
    return add(evalR(g[0]),mul(evalR(g[1]),tauY));
  };
  ck(eq(tau(tauX),x)&&eq(tau(tauY),y),"deck involution");
  ck(eq(tau(U),U)&&eq(tau(V),V),"fixed Verschiebung coordinates");
  const K0=[add(add(pow(x,2),x),y),x,add(add(pow(x,2),x),mul(x,y))];
  const K1=[add(pow(x,2),y),x,p];
  const W=add(U,V),CC=mul(U,V);
  for(const K of [K0,K1])ck(eq(K[2],add(mul(W,K[0]),mul(CC,K[1]))),"root plane identity");
  const H=[K0.map(a=>pow(a,2)),K1.map(a=>mul(x,pow(a,2)))];
  const poleO=a=>{
    ck(a.every(r=>r[1]===1n),"polynomial coordinate");
    return Math.max(a[0][0]?2*deg(a[0][0]):-Infinity,a[1][0]?2*deg(a[1][0])+3:-Infinity);
  };
  const poles=H.map(v=>v.map(poleO));
  ck(H.every(v=>v.every(a=>poleO(a)<=10)),"split generator pole cap");
  ck(eq(add(mul(H[0][0],H[1][1]),mul(H[1][0],H[0][1])),pow(x,5)),"nonzero minor X^5");
  ck(H.every((v,i)=>v.every((a,j)=>eq(mul(pow(x,5),tau(a)),H[1-i][j]))),"deck swaps split columns");
  ck(eq(U,mul(pow(add(x,one),2),inv(x))),"scalar parity identity");
  const L=[U,V].map(q=>[K0,K1].map(K=>add(K[0],mul(K[1],q))));
  const A=add(add(x,y),one),B=yp,Cc=add(add(add(one,x),pow(x,3)),mul(add(add(one,x),pow(x,2)),y)),Dd=add(Cc,pow(x,2));
  ck(eq(L[0][0],A)&&eq(L[0][1],B)&&eq(mul(x,L[1][0]),Cc)&&eq(mul(x,L[1][1]),Dd),"evaluation numerator identities");
  const ratios=[mul(x,pow(mul(B,inv(A)),2)),mul(x,pow(mul(Dd,inv(Cc)),2))];
  ck(ratios.every(r=>eq(tau(r),inv(r))),"reciprocal ratios");
  // Norms and pole data for degree computation. The binary polynomial
  // backend below uses one bit per coefficient, not the F4 encoding.
  const bdeg=a=>a===0n?-1:a.toString(2).length-1;
  const bpm=(a,b)=>{let s=0n;while(b){if(b&1n)s^=a;b>>=1n;a<<=1n}return s};
  const bqr=(a,b)=>{ck(b!==0n,"binary divisor");let q=0n,d=bdeg(b);while(a&&bdeg(a)>=d){const k=BigInt(bdeg(a)-d);q^=1n<<k;a^=b<<k;}return [q,a];};
  const birred=a=>{if(bdeg(a)<1)return false;for(let b=2n;bdeg(b)<=Math.floor(bdeg(a)/2);b++)if(!bqr(a,b)[1])return false;return true;};
  const badd=([a,b],[c,d])=>[a^c,b^d];
  const bmul=([a,b],[c,d])=>{let p=bpm(b,d);return [bpm(a,c)^bpm(p,9n),bpm(a,d)^bpm(b,c)^bpm(p,2n)]};
  const bzero=[0n,0n],bone=[1n,0n],bx=[2n,0n],ba=[3n,1n],bb=[1n,1n],bc=[11n,7n],bd=[15n,7n];
  const toB=p=>{let a=0n;for(let j=0;j<=deg(p);j++){const b=co(p,j);ck(b<=1,"binary coefficient");if(b)a|=1n<<BigInt(j);}return a;};
  ck([A,B,Cc,Dd].every((q,i)=>q.every((r,j)=>r[1]===1n&&toB(r[0])===[ba,bb,bc,bd][i][j])),"cross-backend numerators");
  const norm=([a,b])=>bmul([a,b],[a^bpm(b,2n),b]);
  const norms=[ba,bb,bc,bd].map(norm);
  ck(norms.every((a,i)=>a[1]===0n&&a[0]===[0xan,0xan,0x9an,0xb2n][i]),"norm polynomials");
  ck(birred(0x3bn)&&birred(0x37n),"degree-five factors irreducible");
  ck(bpm(bpm(2n,3n),0x3bn)===norms[2][0]&&bpm(bpm(2n,3n),0x37n)===norms[3][0],"norm factorizations");
  const at=([a,b],X,Y)=>{let c=0;for(let i=0;i<=bdeg(a);i++)if((a>>BigInt(i))&1n)c^=i===0?1:X;
    let d=0;for(let i=0;i<=bdeg(b);i++)if((b>>BigInt(i))&1n)d^=i===0?1:X;return c^(d&Y);};
  const points=[[0,1],[1,0],[1,1]],pointZeros=[ba,bb,bc,bd].map(a=>points.map(([X,Y])=>at(a,X,Y)===0));
  ck(JSON.stringify(pointZeros)==="[[true,true,false],[true,false,true],[true,false,true],[true,true,false]]","rational zero locations");
  // Fixed irreducible relation in bidegree (14,6), exhibited as 12
  // complementary pairs. Its total parity is even and center absent.
  const support=[[0,2],[1,3],[2,0],[2,2],[2,6],[4,0],[4,2],[4,4],[4,6],[6,2],[6,6],[7,1]];
  const terms=support.flatMap(([i,j])=>[[i,j],[14-i,6-j]]);
  ck(new Set(terms.map(t=>t.join(","))).size===24&&terms.every(([i,j])=>(i+j)%2===0&&!(i===7&&j===3)),"relation parity and reciprocity");
  ck(Math.max(...terms.map(t=>t[0]))===14&&Math.max(...terms.map(t=>t[1]))===6,"relation bidegree");
  const diag=terms.reduce((s,[i,j])=>s^(1n<<BigInt(i+j)),0n);
  ck(diag===0x15150n,"nonzero diagonal specialization");
  const powers=[ba,bb,bc,bd,bx].map(a=>{let r=[bone];for(let i=0;i<40;i++)r.push(bmul(r[i],a));return r;});
  const mon=(a,b,i,j,p)=>{
    ck(i+j>=p&&(i+j-p)%2===0,"square root parity");
    return bmul(bmul(bmul(powers[0][a-i],powers[1][i]),bmul(powers[2][b-j],powers[3][j])),powers[4][(i+j-p)/2]);
  };
  const bpack=a=>{ck(bdeg(a[0])<512&&bdeg(a[1])<512,"packed polynomial capacity");return a[0]|a[1]<<512n;};
  const sumMon=(a,b,ts,p)=>ts.reduce((s,[i,j])=>badd(s,mon(a,b,i,j,p)),bzero);
  ck(bpack(sumMon(14,6,terms,0))===0n,"exact relation after square-root denominator clearing");
  const equalNum=sumMon(20,0,terms.map(([i,j])=>[i+j,0]),0);
  ck(bpack(equalNum)!==0n,"counterexample nonzero all-x numerator");
  // Independently check relation in the rational-field implementation
  // (rather than relying only on the square-root polynomial calculation).
  const ratRelation=terms.reduce((a,[i,j])=>add(a,mul(pow(ratios[0],i),pow(ratios[1],j))),zero);
  ck(iz(ratRelation),"direct rational relation");
  const diagRelation=terms.reduce((a,[i,j])=>add(a,pow(ratios[0],i+j)),zero);
  ck(!iz(diagRelation),"direct rational diagonal nonvanishing");
  const word=(i,j)=>((1<<i)-1)|(((1<<j)-1)<<14);
  const words=support.map(([i,j])=>word(i,j)),comp=words.map(x=>((1<<20)-1)^x);
  ck(new Set([...words,...comp]).size===24&&[...words,...comp].every(k=>k.toString(2).split("1").length%2===1),"counterexample constant vector support");
  // All label weights (by Hamming class) are computed in polynomial
  // count-pair space, not in the exponential section space.
  const bit=(a,i)=>Boolean(a>>BigInt(i)&1n);
  const parityCount=(a,b,p)=>((a+1)*(b+1)+(a%2===0&&b%2===0?(p===0?1:-1):0))/2;
  const fixed=(a,b,p)=>a%2===0&&b%2===0&&((a+b)/2)%2===p?1:0;
  function predicted(a,b,p){
    const ff=fixed(a,b,p),dim=(parityCount(a,b,p)-ff)/2;
    const rel=a>=14&&b>=6?(parityCount(a-14,b-6,p)+ff)/2:0;
    return {dim,rel,rank:dim-rel};
  }
  let countSystems=0,columns=0,relationChecks=0,dominanceFailures=0;
  const cases=[];
  for(let N=2;N<=32;N+=2)for(let t=0;t<2;t++){
    const p=(N/2+t)%2,ranks=[],failed=[];
    for(let b=0;b<=N;b++){
      const a=N-b,cs=[];
      for(let i=0;i<=a;i++)for(let j=0;j<=b;j++)if((i+j)%2===p&&(i<a-i||i===a-i&&j<b-j))cs.push([i,j]);
      const P=new Map();let fail=false,dependencies=0;
      for(let k=0;k<cs.length;k++){
        const [i,j]=cs[k];
        let q=bpack(badd(mon(a,b,i,j,p),mon(a,b,a-i,b-j,p)));
        let v=bpack(badd(mon(N,0,i+j,0,p),mon(N,0,N-i-j,0,p)));
        let mask=1n<<BigInt(k);
        while(q){const r=P.get(bdeg(q));if(r===undefined){P.set(bdeg(q),[q,v,mask]);break;}q^=r[0];v^=r[1];mask^=r[2];}
        if(q===0n){
          dependencies++;
          const ss=cs.filter((_,i)=>bit(mask,i)).flatMap(([i,j])=>[[i,j],[a-i,b-j]]);
          ck(bpack(sumMon(a,b,ss,p))===0n,"independent dependency check");
          ck(bpack(sumMon(N,0,ss.map(([i,j])=>[i+j,0]),p))===v,"independent diagonal dependency");
          relationChecks++;
          if(v)fail=true;
        }
      }
      const pred=predicted(a,b,p);
      ck(cs.length===pred.dim&&dependencies===pred.rel&&P.size===pred.rank,"exact rank law N="+N+" b="+b+" t="+t);
      const predFailure=a>=14&&b>=6&&(N>=24||N===20&&t===0||N===22&&(t===1||b%2===0));
      ck(fail===predFailure,"complete dominance failure classification");
      if(fail){failed.push(b);dominanceFailures++;}
      countSystems++;columns+=cs.length;ranks.push(P.size);
    }
    const r=t===0?Math.floor(N/4):Math.floor((N+2)/4);
    ck(ranks[0]===r&&ranks[N]===r,"all-equal rank law");
    ck((failed.length>0)===(N>20||N===20&&t===0),"first failure and subsequent failure existence");
    cases.push({N,twist:t?"P":"O",equal_rank:r,ranks,failed_hamming_weights:failed});
  }
  return {status:"PASS",curve:"F2[X,Y]/(Y^2+XY+X^3+1)",encoding:"cover rational values use two bits per coefficient; binary relation numerators use one bit per coefficient",
    cover:{U:enc(U),V:enc(V),tauX:enc(tauX),tauY:enc(tauY),root_generators:[K0,K1].map(v=>v.map(enc)),split_generators:H.map(v=>v.map(enc)),pole_orders:poles,ratios:ratios.map(enc),norms:norms.map(a=>a.map(v=>"0x"+v.toString(16))),pointZeros},
    relation:{bidegree:[14,6],support_pairs:support,terms,diagonal:"0x"+diag.toString(16),equal_numerator:equalNum.map(a=>"0x"+a.toString(16)),rational_diagonal:enc(diagRelation),counterexample:{N:20,twist:"O",label_y_count:6,words,complements:comp}},
    cases,countSystems,columns,relationChecks,dominanceFailures};
}
console.log(JSON.stringify(run(),null,2));
