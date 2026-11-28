// HP-01H: complex-pair fidelity certificate and alternating cubic phase gauges.
function hAudit(){
  const assert=(c,m)=>{if(!c)throw Error(m)};
  const arr=(n,f)=>Array.from({length:n},(_,i)=>f(i));
  let seed=0x48201128;
  const rng=()=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return(seed>>>0)/4294967296};
  const parity=x=>{let b=0;while(x){b^=1;x&=x-1}return b};
  const sign=b=>b?-1:1;
  const sq=z=>z[0]*z[0]+z[1]*z[1];
  const cross=(a,b)=>[a[0]*b[0]+a[1]*b[1],a[1]*b[0]-a[0]*b[1]];
  const unit=v=>{let r=Math.sqrt(v.reduce((z,x)=>z+sq(x),0));return v.map(x=>x.map(y=>y/r))};
  let pair=[];
  for(let N of [4,8,16,32]){
    let residual=0,massResidual=0,simulatorResidual=0,maxScoreRatio=0,checks=0;
    for(let t=0;t<16;t++){
      let a=unit(arr(N,()=>[rng()-.5,rng()-.5])),b=t===0?a:unit(arr(N,()=>[rng()-.5,rng()-.5]));
      let L=N*Math.max(...a.map(sq)),dot=[0,0];
      for(let x=0;x<N;x++){let z=cross(b[x],a[x]);dot[0]+=z[0];dot[1]+=z[1]}
      let mass=0,expected=0;
      for(let x=0;x<N;x++)for(let y=0;y<N;y++){
        let ab=cross(a[x],a[y]),bb=cross(b[x],b[y]),norm=sq(b[x])+sq(b[y]);
        for(let basis=0;basis<2;basis++)for(let c of [-1,1]){
          let p=(norm+2*c*bb[basis])/(8*N),score=2*N*c*ab[basis];
          assert(p>=-1e-15,"negative probability");
          let simulated=norm?norm/(4*N)*(.5+c*bb[basis]/norm):0;
          simulatorResidual=Math.max(simulatorResidual,Math.abs(simulated-p));
          expected+=p*score;mass+=p;
          maxScoreRatio=Math.max(maxScoreRatio,Math.abs(score)/(2*L));checks++;
        }
      }
      residual=Math.max(residual,Math.abs(expected-sq(dot)));massResidual=Math.max(massResidual,Math.abs(mass-1));
    }
    assert(residual<1e-12&&massResidual<1e-12&&simulatorResidual<1e-12&&maxScoreRatio<=1+1e-12,"pair score");
    pair.push({N,checks,maxFidelityResidual:residual,maxMassResidual:massResidual,maxClassicalSimulationResidual:simulatorResidual,maxScoreOver2L:maxScoreRatio});
  }
  function had(v){v=v.slice();let N=v.length;for(let h=1;h<N;h*=2)for(let i=0;i<N;i+=2*h)for(let j=i;j<i+h;j++){let a=v[j],b=v[j+h];v[j]=a+b;v[j+h]=a-b}return v.map(x=>x/Math.sqrt(N))}
  function degree(f,n){let b=f.map(x=>x===-1?1:0);for(let i=0;i<n;i++)for(let j=0;j<b.length;j++)if(j&(1<<i))b[j]^=b[j^(1<<i)];return Math.max(...b.map((x,i)=>x?i.toString(2).replace(/0/g,"").length:0))}
  function phase(n){let N=1<<n,masks=arr(N,i=>i).filter(x=>{let m=x.toString(2).replace(/0/g,"").length;return m>=1&&m<=3&&rng()<.5});return arr(N,x=>sign(masks.reduce((b,m)=>b^((x&m)===m?1:0),0)))}
  const normalized=f=>f.map(x=>x*f[0]);
  const shifted=(f,t)=>normalized(f.map((_,x)=>f[x^t]));
  const linear=(f,t)=>f.map((a,x)=>a*sign(parity(t&x)));
  function state(h){let N=h[0].length;let a=had(h[0].map(x=>x/Math.sqrt(N)));a=had(a.map((x,i)=>x*h[1][i]));return a.map((x,i)=>x*h[2][i])}
  const fidelity=(a,b)=>a.reduce((z,x,i)=>z+x*b[i],0)**2;
  let candidate=[];
  for(let n of [4,6,8,10]){
    let N=1<<n,states=[],L=[],minGaugeFidelity=1,gaugeChecks=0;
    for(let j=0;j<16;j++){
      let key=[phase(n),phase(n),phase(n)],s=state(key);states.push(s);L.push(N*Math.max(...s.map(x=>x*x)));
      // Gauge A: h1+=linear(t), h2(x)->h2(x+t), h3+=linear(t).
      // Gauge B: h1(x)->h1(x+t), h2+=linear(t), h3 fixed.
      let ts=n<=6?arr(N-1,t=>t+1):arr(n,i=>1<<i).concat([N-1]);
      for(let t of ts){
        for(let alias of [[linear(key[0],t),shifted(key[1],t),linear(key[2],t)],[shifted(key[0],t),linear(key[1],t),key[2]]]){
          assert(alias.every(f=>f[0]===1&&degree(f,n)<=3),"alias leaves key family");
          let F=fidelity(s,state(alias));minGaugeFidelity=Math.min(minGaugeFidelity,F);assert(Math.abs(F-1)<1e-10,"gauge failure");gaugeChecks++;
        }
      }
    }
    let overlap=[];
    for(let a=0;a<states.length;a++)for(let b=a+1;b<states.length;b++)overlap.push(fidelity(states[a],states[b]));
    let avg=L.reduce((a,b)=>a+b,0)/L.length;
    candidate.push({n,keys:states.length,gaugeChecks,minGaugeFidelity,meanPeakL:avg,maxPeakL:Math.max(...L),randomPairCount:overlap.length,maxRandomPairFidelity:Math.max(...overlap),meanRandomPairFidelity:overlap.reduce((a,b)=>a+b,0)/overlap.length})
  }
  return {schema:"HP-01H-extension.v1",seed:"0x48201128",pair,candidate,scope:"Toy fidelity and gauge identities; no efficient certification sampler for alternating cubic layers asserted."}
}
console.log(JSON.stringify(hAudit(), null, 2));
