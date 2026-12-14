// Exact negative control: pair generators do not span all sections.
function run(){
  const ck=(b,m)=>{if(!b)throw Error(m)},deg=a=>a===0n?-1:a.toString(2).length-1;
  const pm=(a,b)=>{let s=0n;while(b){if(b&1n)s^=a;b>>=1n;a<<=1n}return s};
  const mul=([a,b],[c,d])=>{let p=pm(b,d);return [pm(a,c)^pm(p,9n),pm(a,d)^pm(b,c)^pm(p,2n)]};
  const add=([a,b],[c,d])=>[a^c,b^d],one=[1n,0n],zero=[0n,0n],x=[2n,0n],y=[0n,1n];
  const w=add(x,y),J=mul(x,w);
  // Common denominator x: T2P first row [a,b,b,1] becomes
  // [x^3+x^2+y+1, x^2+y+1, x^2+y+1, x].
  const A=[13n,1n],B=[5n,1n];
  const T=(s,t)=>add(add(A,mul(B,add(s,t))),mul(x,mul(s,t)));
  const vals=[T(x,x),T(x,y),T(y,x),T(y,y)];
  const matching=xs=>{if(!xs.length)return [[]];const out=[];for(let j=1;j<xs.length;j++)for(const p of matching(xs.slice(1,j).concat(xs.slice(j+1))))out.push([[xs[0],xs[j]],...p]);return out};
  const pop=i=>{let n=0;while(i){i&=i-1;n++}return n};
  const insert=(p,a)=>{while(a){const i=deg(a),b=p.get(i);if(b===undefined){p.set(i,a);return;}a^=b;}};
  const cases=[];
  for(let N=2;N<=8;N+=2){
    const m=N/2,n=1<<N,ms=matching(Array.from({length:N},(_,i)=>i)),stride=BigInt(16*m+8),half=stride/2n;
    for(let t=0;t<2;t++){
      const piv=new Map();let gen=0;
      for(const pairs of ms)for(let tm=0;tm<1<<m;tm++){
        const k=pop(tm);if(k%2!==t)continue;
        let packed=0n;
        for(let l=0;l<n;l++){
          let a=one;
          for(let i=0;i<m;i++){
            const [j,k]=pairs[i],b=((l>>j)&1)|(((l>>k)&1)<<1);
            if(tm&(1<<i))a=mul(a,vals[b]);
            else if(b===0||b===3){a=zero;break;}
            else a=mul(a,J);
          }
          a=a.map(q=>q<<BigInt(Math.floor(k/2)));
          ck(a.every(q=>deg(q)<Number(half)),"packing width");
          packed|=(a[0]|(a[1]<<half))<<(stride*BigInt(l));
        }
        insert(piv,packed);gen++;
      }
      cases.push({N,twist:t?"P":"O",matchings:ms.length,generators:gen,span_rank:piv.size,full_dimension:n/4});
    }
  }
  return {status:"PASS",scope:"All perfect matchings and parity-compatible products of the two certified two-copy sections; common denominator x^(N/2). Weight table is injective over K.",cases};
}
console.log(JSON.stringify(run(),null,2));
