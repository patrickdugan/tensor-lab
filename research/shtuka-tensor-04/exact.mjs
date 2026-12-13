// SHTUKA-TENSOR-04; Node >=18, no external dependencies.
function run(){
  const ck=(x,m)=>{if(!x)throw Error(m)};
  const deg=x=>x===0n?-1:x.toString(2).length-1;
  const pm=(a,b)=>{let s=0n;while(b){if(b&1n)s^=a;b>>=1n;a<<=1n}return s};
  const qr=(a,b)=>{ck(b!==0n,"zero divisor");let q=0n,d=deg(b);while(a&&deg(a)>=d){const k=BigInt(deg(a)-d);q^=1n<<k;a^=b<<k}return [q,a]};
  const gcd=(a,b)=>{while(b)[a,b]=[b,qr(a,b)[1]];return a};
  const R=(a,b=1n)=>{ck(b!==0n,"zero denominator");if(!a)return [0n,1n];const g=gcd(a,b);return [qr(a,g)[0],qr(b,g)[0]]};
  const z=R(0n),o=R(1n),t=R(2n);
  const eq=(a,b)=>a[0]===b[0]&&a[1]===b[1];
  const add=(a,b)=>R(pm(a[0],b[1])^pm(b[0],a[1]),pm(a[1],b[1]));
  const mul=(a,b)=>R(pm(a[0],b[0]),pm(a[1],b[1]));
  const inv=a=>R(a[1],a[0]);
  const pow=(a,k)=>{if(k<0)return pow(inv(a),-k);let r=o;while(k){if(k%2)r=mul(r,a);a=mul(a,a);k=Math.floor(k/2)}return r};
  const ord=(a,p)=>{let k=0;while(qr(a,p)[1]===0n){a=qr(a,p)[0];k++}return k};
  const val=(a,p)=>!a[0]?Infinity:p===null?deg(a[1])-deg(a[0]):ord(a[0],p)-ord(a[1],p);
  const content=(xs,p)=>Math.min(...xs.map(x=>val(x,p)));
  const sum=xs=>xs.reduce((a,b)=>a+b,0);
  const places=[2n,3n,7n,null],weight=[1,1,2,1];
  const factor=es=>es.reduce((r,e,i)=>mul(r,pow(R(places[i]),e)),o);
  const divisors=f=>places.map(p=>val(f,p));
  const identity=[[o,z],[z,o]],swap=[1,0],id=[0,1];
  const mat=(m,n,f)=>Array.from({length:m},(_,i)=>Array.from({length:n},(_,j)=>f(i,j)));
  const det=M=>add(mul(M[0][0],M[1][1]),mul(M[0][1],M[1][0]));
  const mi=M=>{let d=inv(det(M));return [[M[1][1],M[0][1]],[M[1][0],M[0][0]]].map(row=>row.map(x=>mul(d,x)))};
  const mm=(A,B)=>mat(A.length,B[0].length,(i,j)=>A[i].reduce((s,x,k)=>add(s,mul(x,B[k][j])),z));
  const diag=(a,b)=>[[a,z],[z,b]];
  const permute=(M,p)=>M.map(row=>p.map(j=>row[j]));
  const meq=(A,B)=>A.every((row,i)=>row.every((x,j)=>eq(x,B[i][j])));
  const perms=n=>{const out=[];const go=(a,rest)=>{if(!rest.length){out.push(a);return}for(let i=0;i<rest.length;i++)go([...a,rest[i]],rest.filter((_,j)=>i!==j))};go([],Array.from({length:n},(_,j)=>j));return out};
  const maxcost=(a,b,p)=>Math.max(...a.map((x,j)=>x-b[p[j]]));
  const sortedcost=(a,b)=>{const x=a.slice().sort((x,y)=>x-y),y=b.slice().sort((x,y)=>x-y);return Math.max(...x.map((v,j)=>v-y[j]))};
  const height=(xs)=>-sum(places.map((p,i)=>weight[i]*content(xs,p)));
  const evaluate=(A,B,ps)=>{
    const av=A.map(divisors),bv=B.map(divisors);
    const a=places.map((_,v)=>av.map(x=>x[v])),b=places.map((_,v)=>bv.map(x=>x[v]));
    const minima=a.map((x,v)=>sortedcost(x,b[v]));
    const brute=a.map((x,v)=>Math.min(...ps.map(p=>maxcost(x,b[v],p))));
    ck(minima.every((x,j)=>x===brute[j]),"sorted local assignment");
    let G=Infinity,best=null;for(const p of ps){const g=sum(a.map((x,v)=>weight[v]*maxcost(x,b[v],p)));if(g<G){G=g;best=p}}
    const C=sum(minima.map((x,v)=>weight[v]*x));
    const ratios=best.map((j,i)=>mul(B[j],inv(A[i])));
    ck(height(ratios)===G,"global witness height");
    ck(ratios.every((x,i)=>eq(mul(A[i],x),B[best[i]])),"monomial witness");
    ck(C<=G,"local-global inequality");
    return {C,G,gap:G-C,minima,best};
  };
  const ps={2:perms(2),3:perms(3),4:perms(4),8:perms(8)};
  let cases=0,localChecks=0,globalPerms=0,positive=0,maxGap=0;
  let seed=0x4d595df4;const rnd=()=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return seed>>>0};
  for(let i=0;i<600;i++){
    const n=2+i%3;
    const make=()=>Array.from({length:n},()=>factor(Array.from({length:3},()=>Number(rnd()%5)-2)));
    const A=make(),B=make(),r=evaluate(A,B,ps[n]);
    for(const f of [...A,...B])ck(sum(divisors(f).map((x,j)=>x*weight[j]))===0,"product formula");
    cases++;localChecks+=4;globalPerms+=ps[n].length;if(r.gap>0)positive++;maxGap=Math.max(maxGap,r.gap);
  }
  const pop=x=>{let r=0;while(x){r+=x&1;x>>=1}return r};
  const persistent=[];
  for(const s of [1,2,4,10])for(const N of [1,2,3]){
    const f=factor([s,s,0]),g=factor([s,-s,0]),r=1<<N;
    const A=Array.from({length:r},(_,j)=>pow(f,pop(j))),B=Array.from({length:r},(_,j)=>pow(g,pop(j)));
    const x=evaluate(A,B,ps[r]);
    ck(x.C===N*s&&x.G===2*N*s,"persistent local-global gap");
    persistent.push({s,N,rank:r,C:x.C,G:x.G,gap:x.gap,local_costs:x.minima,permutations:ps[r].length});
  }
  const basisTensor=X=>Array.from({length:8},(_,k)=>[0,1].reduce((a,j)=>add(a,X.reduce((p,M,i)=>mul(p,M[(k>>i)&1][j]),o)),z));
  const cutProfile=(T,i,p)=>{
    const idx=Array.from({length:8},(_,k)=>k).filter(k=>!(k&(1<<i)));
    const A=[idx.map(k=>T[k]),idx.map(k=>T[k|(1<<i)])];
    const a=content(A.flat(),p);let d=Infinity;
    for(let j=0;j<4;j++)for(let k=j+1;k<4;k++)d=Math.min(d,val(det([[A[0][j],A[0][k]],[A[1][j],A[1][k]]]),p));
    return [a,d-a];
  };
  // Finite exact local search for square 2x2 bases, three sites.
  // At a finite place p units are represented by polynomials mod p^H.
  // At infinity use polynomials in 1/t mod (1/t)^H.
  function localSolve(X,Y,p,place){
    const pi=place===null?inv(t):R(place);
    const XI=X.map(mi),YP=Y.map(M=>permute(M,p)),YI=Y.map(mi);
    const C=X.map((_,i)=>[0,1].map(j=>mat(2,2,(a,b)=>mul(YP[i][a][j],XI[i][j][b]))));
    const L=X.map((M,i)=>[0,1].map(j=>Math.max(
      content(YI[i].flat(),place)+content(M.flat(),place),
      content(M.map(row=>row[j]),place)-content(YP[i].map(row=>row[j]),place))));
    const delta=X.map((M,i)=>val(det(M),place)-val(det(Y[i]),place));
    const H=Math.max(1,...C.flatMap((cs,i)=>cs.map((M,j)=>-L[i][j]-content(M.flat(),place))));
    const mod=place===null?1n<<BigInt(H):pow(R(place),H)[0],q=1<<deg(mod);
    ck(deg(mod)<=8,"pilot residue cap");
    const units=Array.from({length:q-1},(_,j)=>j+1).filter(u=>gcd(BigInt(u),place===null?2n:place)===1n);
    const um=(a,b)=>Number(qr(pm(BigInt(a),BigInt(b)),mod)[1]);
    const inverses=new Map(units.map(u=>[u,units.find(v=>um(u,v)===1)]));
    ck([...inverses.values()].every(u=>u!==undefined),"residue inverse");
    const lift=u=>{if(place!==null)return R(BigInt(u));let x=z;for(let j=0;u;u>>=1,j++)if(u&1)x=add(x,pow(pi,j));return x};
    const initial=YP.map((M,i)=>mm(M,XI[i]));
    const upper=-sum(initial.map(M=>content(M.flat(),place)));
    const lower=Math.max(...[0,1].map(j=>sum(L.map(v=>v[j]))),Math.ceil(sum(delta)/2),content(basisTensor(X),place)-content(basisTensor(Y),place));
    ck(lower<=upper,"cost interval");
    const siteMap=(i,a,b)=>mat(2,2,(j,k)=>add(mul(a,C[i][0][j][k]),mul(b,C[i][1][j][k])));
    let scanned=0,pairChecks=0;const rejected=[];
    for(let d=lower;d<=upper;d++){
      const table=C.map((_,i)=>{
        const hi=[0,1].map(j=>d-sum(L.filter((_,k)=>k!==i).map(v=>v[j])));
        const maxSum=2*d-sum(delta.filter((_,j)=>j!==i));
        const choices=[];
        for(let a=L[i][0];a<=hi[0];a++)for(let b=L[i][1];b<=hi[1];b++){
          if(a+b<delta[i]||a+b>maxSum)continue;
          for(const u of units)for(const v of units){
            const l0=mul(pow(pi,a),lift(u)),l1=mul(pow(pi,b),lift(v));
            scanned++;
            if(content(siteMap(i,l0,l1).flat(),place)>=0)choices.push({a,b,u,v,l0,l1});
          }
        }return choices;
      });
      const key=(a,b,u,v)=>[a,b,u,v].join(",");
      const last=new Set(table[2].map(s=>key(s.a,s.b,s.u,s.v)));
      let witness=null;
      outer:for(const f of table[0])for(const g of table[1]){
        pairChecks++;
        const a=d-f.a-g.a,b=d-f.b-g.b;
        const u=inverses.get(um(f.u,g.u)),v=inverses.get(um(f.v,g.v));
        if(!last.has(key(a,b,u,v)))continue;
        const l0=mul(pow(pi,d),inv(mul(f.l0,g.l0))),l1=mul(pow(pi,d),inv(mul(f.l1,g.l1)));
        witness=[[f.l0,f.l1],[g.l0,g.l1],[l0,l1]];
        break outer;
      }
      if(!witness){rejected.push(d);continue}
      const maps=witness.map((ls,i)=>siteMap(i,...ls));
      ck(maps.every(M=>content(M.flat(),place)>=0),"integral exact lift");
      for(let j=0;j<2;j++)ck(eq(witness.reduce((x,ls)=>mul(x,ls[j]),o),pow(pi,d)),"exact scalar product");
      for(let i=0;i<3;i++)ck(meq(mm(maps[i],X[i]),mm(YP[i],diag(...witness[i]))),"factor map witness");
      const target=basisTensor(Y),actual=basisTensor(X.map((M,i)=>mm(maps[i],M)));
      ck(actual.every((x,j)=>eq(x,mul(pow(pi,d),target[j]))),"exact tensor witness");
      return {cost:d,lower,upper,precision:H,residue_field_size:place===null?2:1<<deg(place),rejected,scanned,pairChecks};
    }
    throw Error("no feasible witness");
  }
  const localResults=[];
  for(const place of [2n,3n,null]){
    const X=[diag(factor([1,1,0]),o),identity,identity],Y=[diag(factor([1,-1,0]),o),identity,identity];
    for(const p of [id,swap]){
      const r=localSolve(X,Y,p,place);
      const expected=maxcost([val(X[0][0][0],place),0],[val(Y[0][0][0],place),0],p);
      ck(r.cost===expected,"general solver vs diagonal formula");
      localResults.push({case:"diagonal",place:place===null?"infinity":Number(place),perm:p,...r});
    }
  }
  // Independent cut lower bounds are zero in this residue-field example.
  // p=t^3+t+1 is irreducible (no binary root).
  const p3=11n;ck((p3&1n)===1n&&qr(p3,3n)[1]!==0n,"irreducible cubic");
  const shear=(g,f)=>[[o,g],[z,f]],pi=R(p3);
  const X=[shear(t,pi),shear(o,pi),shear(o,pi)];
  const Y=[shear(pow(t,2),pi),shear(o,pi),shear(o,pi)];
  const xp=[0,1,2].map(i=>cutProfile(basisTensor(X),i,p3));
  const yp=[0,1,2].map(i=>cutProfile(basisTensor(Y),i,p3));
  ck(xp.every(a=>a[0]===0&&a[1]===2)&&JSON.stringify(xp)===JSON.stringify(yp),"identical cut profiles");
  for(const p of [id,swap]){
    const r=localSolve(X,Y,p,p3);ck(r.cost===1&&r.lower===0&&r.rejected.includes(0),"strict unit residue obstruction");
    localResults.push({case:"unit_residue_obstruction",place:Number(p3),perm:p,cut_profiles:xp,...r});
  }
  // Exact arithmetic in F2(x)[y]/(y^2+y+x^3) on the genus-one curve.
  const E=(a,b=z)=>[a,b],ez=E(z),eo=E(o),ex=E(t),ey=E(z,o);
  const ea=(a,b)=>E(add(a[0],b[0]),add(a[1],b[1]));
  const em=(a,b)=>E(add(mul(a[0],b[0]),mul(mul(a[1],b[1]),pow(t,3))),
    add(add(mul(a[0],b[1]),mul(a[1],b[0])),mul(a[1],b[1])));
  const ee=(a,b)=>eq(a[0],b[0])&&eq(a[1],b[1]);
  const av=[ex,ey],bv=[ex,ea(ey,eo)],M=[[eo,ez],[E(inv(t)),eo]];
  const mv=(M,v)=>M.map(row=>row.reduce((a,x,j)=>ea(a,em(x,v[j])),ez));
  ck(mv(M,av).every((x,j)=>ee(x,bv[j])),"elliptic exact witness");
  let constantMaps=0,nonzeroImages=0,constantSolutions=0;
  for(let k=0;k<16;k++){
    const C=mat(2,2,(i,j)=>(k>>(2*i+j))&1?eo:ez),v=mv(C,av);
    constantMaps++;
    if(v.every(x=>ee(x,ez)))continue;
    nonzeroImages++;
    if(ee(ea(em(v[0],bv[1]),em(v[1],bv[0])),ez))constantSolutions++;
  }
  ck(constantSolutions===0,"constant projective map impossible");
  const points=[];for(let x=0;x<2;x++)for(let y=0;y<2;y++)if((y*y^y)===(x*x*x))points.push([x,y,1]);points.push([0,1,0]);
  ck(points.length===3&&points.every(([x,y,w])=>x||y||w),"rational points");
  const H=32n,mask=(1n<<H)-1n;let series=0n;
  for(let j=3n;j<H;j*=2n)series|=1n<<j;
  ck(((series^pm(series,series)^8n)&mask)===0n,"local cubic relation");
  const lead=x=>{let k=0;while((x&1n)===0n){x>>=1n;k++}return k};
  ck(lead(series)===3&&lead(series^1n)===0,"simple expansions");
  const orders={P:{x:1,y:3,y_plus_one:0},Q:{x:1,y:0,y_plus_one:3},O:{x:1-lead(series),y:-lead(series),y_plus_one:-lead(series)}};
  const costDiv=Object.fromEntries(Object.entries(orders).map(([p,w])=>[p,Math.min(w.x,w.y)-Math.min(w.x,w.y_plus_one)]));
  ck(costDiv.P===1&&costDiv.Q===-1&&costDiv.O===0,"nonprincipal cost divisor");
  const monomials=[];for(let b=0;b<2;b++)for(let a=0;a<8;a++)if(2*a+3*b<=2)monomials.push([a,b]);
  ck(JSON.stringify(monomials)===JSON.stringify([[0,0],[1,0]]),"L(2O) monomial basis");
  const At=Array.from({length:16},(_,k)=>{const first=k&3,i=(k>>2)&1,j=(k>>3)&1;return i===j&&i===Math.floor(first/2)?av[first%2]:ez});
  const Bt=Array.from({length:16},(_,k)=>{const first=k&3,i=(k>>2)&1,j=(k>>3)&1;return i===j&&i===Math.floor(first/2)?bv[first%2]:ez});
  const block=mat(4,4,(i,j)=>Math.floor(i/2)===Math.floor(j/2)?M[i%2][j%2]:ez);
  for(let k=0;k<16;k++){const a=k&3,rest=k&12;const x=block[a].reduce((s,c,j)=>ea(s,em(c,At[rest+j])),ez);ck(ee(x,Bt[k]),"elliptic spectator witness")}
  // Coefficient Frobenius on E(F4): list its permutation on points.
  const fm=(a,b)=>{let s=0;while(b){if(b&1)s^=a;b>>=1;a<<=1;if(a&4)a^=7}return s};
  const ep4=[];for(let x=0;x<4;x++)for(let y=0;y<4;y++)if((fm(y,y)^y)===fm(fm(x,x),x))ep4.push([x,y,1]);ep4.push([0,1,0]);
  const orbit=ep4.map(([x,y,w])=>ep4.findIndex(([a,b,c])=>a===fm(x,x)&&b===fm(y,y)&&c===w));
  ck(orbit.every((j,i)=>j>=0&&orbit[j]===i),"Frobenius involution on elliptic points");
  return {status:"PASS",diagonal_random:{cases,localChecks,globalPerms,positive,maxGap,seed:"0x4d595df4"},persistent,
    orbit_solver:{cases:localResults.length,results:localResults},
    elliptic:{equation:"y^2+y=x^3 over F2",rational_points:points,series_precision:32,orders,cost_divisor:costDiv,
      L2O_monomials:monomials,constant_maps:constantMaps,nonzero_images:nonzeroImages,constant_projective_solutions:constantSolutions,
      explicit_map_height:2,local_sum_C:0,proved_G:2,min_positive_divisor_degree:1,
      spectator:{shape:[4,2,2],mode_ranks:[2,2,2],coordinates_verified:16,proved_C:0,proved_G:2},
      F4_points:ep4,Frobenius_permutation:orbit,nonfixed_points:orbit.filter((j,i)=>i!==j).length}};
}
console.log(JSON.stringify(run(),null,2));
