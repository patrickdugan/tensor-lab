// HP-01A-H standalone deterministic CPU campaign. Node >=18.
function campaign() {
  const assert=(b,m)=>{if(!b)throw Error(m)};
  const arr=(n,f)=>Array.from({length:n},(_,i)=>f(i));
  const mod=(x,p)=>((x%p)+p)%p;
  const parity=x=>{let b=0;while(x){b^=1;x&=x-1}return b};
  const sign=b=>b?-1:1;
  function walsh(v){v=v.slice();for(let h=1;h<v.length;h*=2)for(let i=0;i<v.length;i+=2*h)for(let j=i;j<i+h;j++){let a=v[j],b=v[j+h];v[j]=a+b;v[j+h]=a-b}return v}
  function rank(v,n){let b=arr(n,()=>0),r=0;for(let x of v)for(let j=n-1;j>=0&&x;j--)if(x&(1<<j)){if(b[j])x^=b[j];else{b[j]=x;r++;break}}return r}
  let seed=0x48101128;
  const rng=()=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return(seed>>>0)/4294967296};
  const draw=n=>Math.floor(rng()*n);
  const pick=w=>{let t=rng()*w.reduce((a,b)=>a+b,0);for(let i=0;i<w.length;i++){t-=w[i];if(t<0)return i}return w.length-1};
  function gfMul(a,b,m,poly){let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&(1<<m))a^=poly}return z}
  function gfPow(a,k,m,poly){let z=1;while(k){if(k&1)z=gfMul(z,a,m,poly);a=gfMul(a,a,m,poly);k>>=1}return z}
  function trace(a,m,field,poly){let z=0;for(let i=0;i<m;i++){z^=a;a=gfMul(a,a,field,poly)}assert(z===0||z===1,"trace not binary");return z}
  function degree(f,n){let b=f.map(x=>x===-1?1:0);for(let i=0;i<n;i++)for(let j=0;j<b.length;j++)if(j&(1<<i))b[j]^=b[j^(1<<i)];return Math.max(...b.map((x,i)=>x?i.toString(2).replace(/0/g,"").length:0))}
  function families(n){
    let m=n/2,q=1<<m,N=q*q,poly=m===2?7:11,fieldPoly=n===4?19:67;
    let perm=arr(q,i=>i);for(let i=q-1;i>0;i--){let j=draw(i+1);[perm[i],perm[j]]=[perm[j],perm[i]]}
    let mm=arr(N,z=>sign(parity((z%q)&perm[z>>m])));
    let ps=arr(N,z=>{let x=z%q,y=z>>m;return sign(x!==0&&arr(q/2,t=>t).some(t=>gfMul(t,x,m,poly)===y))});
    let best=null;
    for(let r=2;r<q;r++)for(let b=1;b<N;b++){
      let f=arr(N,z=>sign(trace(gfPow(z,q+1,n,fieldPoly),m,n,fieldPoly)^trace(gfMul(b,gfPow(z,(q-1)*r+1,n,fieldPoly),n,fieldPoly),n,n,fieldPoly)));
      if(walsh(f).every(x=>Math.abs(x)===q)){
        let deg=degree(f,n);if(!best||deg>best.degree)best={f,degree:deg,r,b,fieldPoly};
        if(deg===m)break;
      }
      if(best&&best.degree===m)break;
    }
    assert(best,"no verified Niho-exponent example");
    return [{name:"MM",f:mm,parameters:{perm}},{name:"partial_spread",f:ps,parameters:{slopes:arr(q/2,t=>t),poly}},{name:"Niho_exponent_binomial",f:best.f,parameters:{r:best.r,b:best.b,fieldPoly}}]
  }
  const A=[],B=[];
  for(let n of [4,6]){
    let N=1<<n;
    for(let {name,f,parameters} of families(n)){
      let W=walsh(f);assert(W.every(x=>x*x===N),"not bent");
      let derivGood=0,derivBad=0,bellChecks=0,dualChecks=0;
      let histogram={};
      for(let s=0;s<N;s++){
        let fs=arr(N,x=>f[x^s]),Ws=walsh(fs);
        let echo=arr(N,t=>f.reduce((z,a,x)=>z+a*fs[x^t],0));
        assert(echo.every((a,t)=>a===(t===s?N:0)),"echo");
        let dual=walsh(arr(N,u=>W[u]*Ws[u]));
        assert(dual.every((a,t)=>a===(t===s?N*N:0)),"dual");dualChecks++;
        let dw=walsh(arr(N,x=>f[x]*fs[x]));
        let support=arr(N,i=>i).filter(i=>dw[i]!==0);
        assert(support.every(u=>parity(u&s)===0),"derivative parity");
        if(s){let r=rank(support,n);histogram[r]=(histogram[r]||0)+1;if(r===n-1)derivGood++;else derivBad++}
        for(let d=0;d<N;d++){
          let v=arr(N,u=>W[u]*Ws[u^d]),out=walsh(v);
          assert(v.reduce((z,x)=>z+x*x,0)===N*N*N,"nonuniform d");
          for(let w=0;w<N;w++){if(parity(w&d)!==parity(s&d))assert(out[w]===0,"Bell parity violation");bellChecks++}
        }
      }
      A.push({n,name,parameters,degree:degree(f,n),shifts:N,dualChecks,bellChecks,derivativeFullRank:derivGood,derivativeDeficient:derivBad,rankHistogram:histogram});
    }
    // Noisy parity channel: independent output bit errors, not a device-noise model.
    for(let extra of [0,2,4,8])for(let error of [0,0.02,0.05,0.10]){
      let m=n+extra,trials=512,success=0,unique=0;
      for(let t=0;t<trials;t++){
        let s=draw(N),d=arr(m,()=>draw(N)),c=d.map(x=>parity(s&x)^(rng()<error?1:0));
        let costs=arr(N,k=>d.reduce((z,x,i)=>z+(parity(x&k)!==c[i]?1:0),0)),best=Math.min(...costs),winners=arr(N,k=>k).filter(k=>costs[k]===best);
        if(winners.length===1){unique++;if(winners[0]===s)success++}
      }
      let fullRank=arr(n,j=>1-Math.pow(2,j-m)).reduce((a,b)=>a*b,1);
      B.push({n,m,error,trials,unique,success,idealFullRank:fullRank})
    }
  }
  const add=(a,b)=>[a[0]+b[0],a[1]+b[1]],mul=(a,b)=>[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]],conj=a=>[a[0],-a[1]],scale=(a,s)=>[a[0]*s,a[1]*s],abs2=a=>a[0]**2+a[1]**2;
  const e=(k,p)=>{let t=2*Math.PI*mod(k,p)/p;return[Math.cos(t),Math.sin(t)]};
  const sum=v=>v.reduce(add,[0,0]);
  const delta=(a,b)=>Math.sqrt(abs2(add(a,scale(b,-1))));
  const dft=v=>arr(v.length,k=>sum(v.map((a,x)=>mul(typeof a==="number"?[a,0]:a,e(k*x,v.length)))));
  const idft=v=>arr(v.length,k=>scale(sum(v.map((a,x)=>mul(a,e(-k*x,v.length)))),1/v.length));
  const median=a=>{let b=a.slice().sort((x,y)=>x-y),i=b.length>>1;return b.length%2?b[i]:(b[i-1]+b[i])/2};
  const C=[],D=[],E=[],F=[],G=[],H={};
  for(let p of [7,13,31,61,101,257]){
    let squares=new Set(arr(p-1,i=>mod((i+1)**2,p))),chi=x=>mod(x,p)===0?0:squares.has(mod(x,p))?1:-1;
    let inv=arr(p,x=>x?arr(p,i=>i).find(i=>mod(i*x,p)===1):0),half=inv[2];
    let lin=[];
    for(let a of [0,1,p-1]){
      let v=arr(p,x=>chi(x-a)),W=dft(v),out=idft(W.map((z,k)=>scale(z,chi(k))));
      let prob=abs2(out[a])/(p-1);
      assert(Math.abs(prob-(1-1/p))<1e-10,"linear probability");lin.push(prob);
    }
    let discr=p<=61?arr(p-1,i=>i+1):Array.from(new Set([1,2,3,4,5,6,7,8,p-1,p-2,p-3,p-4]));
    let residual=0,reflectionResidual=0,wrong=[],oracle=[],tv=[],ratio=[];
    for(let d of discr){
      let v=arr(p,x=>chi(x*x-d)),W=dft(v),norm=v.reduce((z,x)=>z+x*x,0);
      assert(delta(W[0],[-1,0])<1e-9,"quadratic DC");
      for(let k=1;k<p;k++){
        let K=sum(arr(p-1,j=>{let t=j+1;return e(k*half*mod(t+d*inv[t],p),p)}));
        residual=Math.max(residual,delta(W[k],K));
        assert(Math.sqrt(abs2(W[k]))<=2*Math.sqrt(p)+1e-8,"Weil Kloosterman");
      }
      let out=idft(W.map((z,k)=>scale(z,chi(k))));
      wrong.push(abs2(out[0])/norm);
      oracle.push((W.reduce((z,a)=>z+Math.sqrt(abs2(a)),0)/p)**2/norm);
      let a=mod(3*d,p),V=dft(arr(p,x=>chi((x-a)**2-d)));
      for(let k=1;k<p;k++)reflectionResidual=Math.max(reflectionResidual,delta(V[p-k],mul(V[k],e(-2*k*a,p))));
      let weights=arr((p-1)/2,j=>2*abs2(W[j+1])),mass=weights.reduce((x,y)=>x+y,0);
      tv.push(weights.reduce((z,w)=>z+Math.abs(w/mass-1/weights.length),0)/2);
      ratio.push(Math.max(...weights)/mass*weights.length);
    }
    assert(residual<1e-8&&reflectionResidual<1e-8,"quadratic Fourier identities");
    C.push({p,discriminants:discr.length,linearSuccess:lin[0],medianWrongDecoder:median(wrong),medianOraclePhase:median(oracle),kloostermanMaxResidual:residual});
    // Multiplicative quotient, both quadratic classes, explicit Jacobi and Gauss sums.
    let g=2,powers;
    for(;g<p;g++){powers=arr(p-1,i=>i===0?1:0);for(let i=1;i<p-1;i++)powers[i]=mod(powers[i-1]*g,p);if(new Set(powers).size===p-1)break}
    assert(g<p,"primitive root");let logs=arr(p,()=>-1);powers.forEach((x,i)=>logs[x]=i);
    let m=(p-1)/2,theta=(a,x)=>x===0?[0,0]:e(a*logs[x],p-1);
    let gauss=arr(p-1,a=>sum(arr(p-1,j=>mul(theta(a,j+1),e(j+1,p)))));
    let jac=(a,b)=>sum(arr(p,x=>mul(theta(a,x),theta(b,mod(1-x,p)))));
    let jacResidual=0;
    for(let k=0;k<p-1;k++){let j=jac(k,m),l=mod(k+m,p-1);
      if(k&&l)jacResidual=Math.max(jacResidual,delta(j,scale(mul(mul(gauss[k],gauss[m]),conj(gauss[l])),1/abs2(gauss[l]))));
    }
    for(let d0 of [1,g]){
      let v=arr(m,j=>chi(powers[2*j]-d0)),norm=v.reduce((z,x)=>z+x*x,0),W=dft(v),res=0;
      for(let k=0;k<m;k++){
        let formula=scale(mul(theta(k,d0),add(jac(k,m),scale(jac(k+m,m),chi(d0)))),chi(-d0)/2);
        res=Math.max(res,delta(W[k],formula));assert(abs2(W[k])<=p+1e-7,"filter not contraction");
      }
      assert(res<1e-8&&jacResidual<1e-8,"Jacobi identity");
      let post=0;
      for(let t of [0,1,m-1]){
        let shifted=arr(m,j=>chi(powers[2*j]-mod(d0*powers[2*t],p))),z=dft(shifted);
        let out=idft(z.map((x,k)=>scale(mul(x,conj(W[k])),1/Math.sqrt(p))));
        post=abs2(out[t])/norm;
        assert(Math.abs(post-norm/p)<1e-9,"matched filter success");
      }
      D.push({p,discriminantClass:chi(d0),generator:g,matchedFilterCorrectAndPostselected:post,jacobiResidual:res,gaussJacobiResidual:jacResidual})
    }
    // Conditional reflection samples, exact likelihood, exhaustive classical decoder (O(p)).
    let trials=128,records=[];
    for(let budget of [2,4,8]){
      let copies=budget*Math.ceil(Math.log2(p)),success=0;
      for(let t=0;t<trials;t++){
        let a=draw(p),d=discr[draw(discr.length)],W=dft(arr(p,x=>chi(x*x-d))),weights=arr(m,j=>2*abs2(W[j+1]));
        let scores=arr(p,()=>0);
        for(let j=0;j<copies;j++){
          let k=1+pick(weights),basis=draw(2),angle=-4*Math.PI*k*a/p,mean=basis?Math.sin(angle):Math.cos(angle),b=rng()<(1+mean)/2?1:-1;
          for(let key=0;key<p;key++){let phase=-4*Math.PI*k*key/p,expect=basis?Math.sin(phase):Math.cos(phase);scores[key]+=Math.log(Math.max(1e-15,(1+b*expect)/2))}
        }
        let max=Math.max(...scores),winners=arr(p,i=>i).filter(i=>Math.abs(scores[i]-max)<1e-9);
        if(winners.length===1&&winners[0]===a)success++;
      }
      records.push({copies,trials,success})
    }
    E.push({p,reflectionResidual,medianFrequencyTVFromUniform:median(tv),maxPairMassRelativeToUniform:Math.max(...ratio),exhaustiveML:records})
  }
  for(let p of [3,5,7,11]){
    let squares=new Set(arr(p-1,i=>mod((i+1)**2,p))),chi=x=>mod(x,p)===0?0:squares.has(mod(x,p))?1:-1;
    let ns=arr(p-1,i=>i+1).find(x=>chi(x)===-1);
    for(let d of [1,ns]){
      let algebraic=0,phase=0,group=0,extra=0;
      let points=arr(p+1,i=>i===p?[1,0]:[i,1]);
      let base=points.map(([x,y])=>chi(x*x-d*y*y));
      for(let a=0;a<p;a++)for(let b=0;b<p;b++)for(let c=0;c<p;c++)for(let h=0;h<p;h++){
        if([a,b,c,h].find(x=>x!==0)!==1||!mod(a*h-b*c,p))continue;group++;
        let l=mod(a*a-d*c*c,p),isAlg=l!==0&&mod(2*(a*b-d*c*h),p)===0&&mod(b*b-d*h*h+d*l,p)===0;
        let v=points.map(([x,y])=>chi((a*x+b*y)**2-d*(c*x+h*y)**2));
        let isPhase=v.every((x,i)=>x===base[i])||v.every((x,i)=>x===-base[i]);
        assert(!isAlg||isPhase,"algebraic stabilizer must stabilize ray");
        if(isAlg)algebraic++;if(isPhase)phase++;if(isPhase&&!isAlg)extra++;
      }
      assert(group===p*(p*p-1)&&algebraic===2*(p-chi(d)),"PGL order");
      F.push({p,class:chi(d),group,algebraicStabilizer:algebraic,phaseRayStabilizer:phase,extra,algebraicOrbit:group/algebraic})
    }
  }
  for(let p of [3,5,7]){
    const q=p**3,sq=new Set(arr(p-1,i=>mod((i+1)**2,p))),ac=z=>{z=mod(z,q);if(z===0)return 1;while(z%p===0)z/=p;return sq.has(z%p)?1:-1};
    let checks=0,maxRatio=0,maxMismatch=0;
    for(let d of arr(p-1,i=>i+1))for(let k of [1,2])for(let u=0;u<p;u++)for(let v=0;v<p;v++){
      let pk=p**k,roots=0,mismatch=0;
      for(let x=0;x<q;x++){let a=x*x-d,b=a+pk*(u+v*x);if(mod(a,pk)===0)roots++;if(ac(a)!==ac(b)){assert(mod(a,pk)===0,"phase differs outside shell");mismatch++}}
      assert(roots<=2*q/pk&&mismatch<=roots,"Hensel shell bound");
      maxRatio=Math.max(maxRatio,mismatch/(2*q/pk));maxMismatch=Math.max(maxMismatch,mismatch/q);checks++;
    }
    G.push({p,modulus:q,checks,maxFractionOfBound:maxRatio,maxMismatch})
  }
  // All real flat binary phase rays on eight coordinates, modulo global sign.
  let N=8,rayCount=1<<(N-1),checks=0,minPairAgreement=1;
  for(let a=0;a<rayCount;a++)for(let b=a+1;b<rayCount;b++){
    let f=arr(N,i=>i===0?1:sign((a>>(i-1))&1)),g=arr(N,i=>i===0?1:sign((b>>(i-1))&1));
    let dot=f.reduce((z,x,i)=>z+x*g[i],0),agree=0;
    for(let x=0;x<N;x++)for(let y=0;y<N;y++)if(f[x]*f[y]===g[x]*g[y])agree++;
    assert(2*agree===N*N+dot*dot,"fingerprint identity");checks++;minPairAgreement=Math.min(minPairAgreement,agree/(N*N));
  }
  H.rayCount=rayCount;H.distinctRayPairs=checks;H.minAgreement=minPairAgreement;H.scope="Finite fingerprint identity; no computational-hardness claim.";
  return {schema:"hidden-phase-01.v1",seed:"0x48101128",A,B,C,D,E,F,G,H};
}
console.log(JSON.stringify(campaign(), null, 2));
