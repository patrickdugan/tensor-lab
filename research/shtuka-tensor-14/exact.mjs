// SHTUKA-TENSOR-14, Node >=18, no dependencies.
function run(){
 const ck=(b,m)=>{if(!b)throw Error(m)},deg=a=>a===0n?-1:a.toString(2).length-1;
 const pm=(a,b)=>{let s=0n;while(b){if(b&1n)s^=a;b>>=1n;a<<=1n}return s};
 const add=([a,b],[c,d])=>[a^c,b^d],mul=([a,b],[c,d])=>{let p=pm(b,d);return [pm(a,c)^pm(p,9n),pm(a,d)^pm(b,c)^pm(p,2n)]};
 const zero=[0n,0n],one=[1n,0n],x=[2n,0n],y=[0n,1n],w=add(x,y),c=mul(x,y);
 const bit=(a,i)=>Boolean(a>>BigInt(i)&1n),par=a=>{let p=0;while(a){a&=a-1n;p^=1}return p};
 const pow=(a,k)=>{let b=one;while(k--)b=mul(b,a);return b},pop=a=>{let n=0;while(a){a&=a-1;n++;}return n};
 const eq=(a,b)=>a[0]===b[0]&&a[1]===b[1],iz=a=>eq(a,zero);
 const hex=a=>"0x"+a.toString(16),enc=a=>a.map(hex);
 const mon=h=>[...Array.from({length:Math.floor(h/2)+1},(_,i)=>[1n<<BigInt(i+1),0n]),...Array.from({length:Math.floor((h-3)/2)+1},(_,i)=>[0n,1n<<BigInt(i+1)])];
 const xp=Array.from({length:9},(_,j)=>pow(x,j)),yp=Array.from({length:9},(_,j)=>pow(y,j));
 let axisRows=0,nullspaceChecks=0,coordinateChecks=0,evalCrossChecks=0,evalRanks=0,inclusionChecks=0,enumerated=0;
 // A basis of GF(2) polynomial vectors, using highest set bit pivots.
 function insert(p,a){
   while(a){const k=deg(a),r=p.get(k);if(r===undefined){p.set(k,a);return true;}a^=r;}
   return false;
 }
 function solve(N,t){
   const h=5*N/2,n=1<<N,B=t?[...mon(h-1),[1n,1n]]:mon(h),m=B.length,maxd=h+(t?1:2);
   ck(m===h,"RR basis dimension");
   const polys=Array.from({length:N+1},(_,a)=>Array.from({length:N+1-a},(_,b)=>B.map(q=>mul(mul(pow(w,a),pow(c,b)),q))));
   // All numerators have common denominator x. The O twist requires
   // divisibility by x and pole bound h+2. The P twist requires vanishing
   // at P, a single binary condition A(0)+B(0)=0, and pole bound h+1.
   const bad=polys.map(r=>r.map(ps=>{
     const out=new Map();
     for(let i=0;i<m;i++)for(let k=0;k<2;k++)for(let d=0;d<=deg(ps[i][k]);d++)if(bit(ps[i][k],d)&&(2*d+3*k>maxd||d===0)){
       const key=d===0&&t?0:2*d+k;
       out.set(key,(out.get(key)||0n)^(1n<<BigInt(i)));
     }
     return [...out].filter(([k,v])=>v);
   }));
   const piv=new Map(),rows=[],shift=Array.from({length:n},(_,i)=>BigInt(i*m));
   for(let j=0;j<3**N;j++){
     let free=0,base=0,k=j;
     for(let i=0;i<N;i++){const d=k%3;k=Math.floor(k/3);if(d===2)free|=1<<i;else if(d===1)base|=1<<i;}
     const fs=pop(free),rs=new Map();
     for(let a=free;;a=(a-1)&free){
       const col=base|a,nb=pop(a);
       for(const [key,row] of bad[fs-nb][nb])rs.set(key,(rs.get(key)||0n)^(row<<shift[col]));
       if(a===0)break;
     }
     for(const row of rs.values())if(row){rows.push(row);insert(piv,row);}
   }
   axisRows+=rows.length;
   const ps=[...piv.keys()].sort((a,b)=>a-b),basis=[];
   for(let i=0;i<n*m;i++)if(!piv.has(i)){
     let a=1n<<BigInt(i);
     for(const p of ps)if(par(a&piv.get(p)))a|=1n<<BigInt(p);
     basis.push(a);
   }
   const dim=basis.length,expected=2**(N-2);
   ck(dim===expected,"known geometric dimension "+N+"/"+t);
   ck(ps.length+dim===n*m,"rank-nullity");
   for(const b of basis)for(const row of rows){ck(!par(b&row),"independent nullspace basis check");nullspaceChecks++;}
   const Fs=basis.map(b=>Array.from({length:n},(_,j)=>B.reduce((s,c,k)=>bit(b,j*m+k)?add(s,c):s,zero)));
   // Independent reconstruction, without using the forbidden coefficient
   // masks, for all basis vectors through N=6.
   if(N<=6)for(const F of Fs)for(let j=0;j<3**N;j++){
     let free=0,base=0,k=j;
     for(let i=0;i<N;i++){let d=k%3;k=Math.floor(k/3);if(d===2)free|=1<<i;else if(d===1)base|=1<<i;}
     let a=zero;
     for(let s=free;;s=(s-1)&free){a=add(a,mul(F[base|s],mul(pow(w,pop(free)-pop(s)),pow(c,pop(s)))));if(s===0)break;}
     ck(2*deg(a[0])<=maxd&&(!a[1]||2*deg(a[1])+3<=maxd),"independent pole bound");
     ck(t?((a[0]^a[1])&1n)===0n:((a[0]|a[1])&1n)===0n,"independent finite-place membership");
     coordinateChecks++;
   }
   // Evaluate the first-row polynomial at every binary label by
   // successive two-way substitutions. Entries still have denominator x.
   const weights=Fs.map(F=>{let A=F.slice();for(let k=0;k<N;k++){const b=1<<k;for(let j=0;j<n;j++)if(!(j&b)){const a=A[j],c=A[j|b];A[j]=add(a,mul(c,x));A[j|b]=add(a,mul(c,y));}}return A;});
   if(N<=6)for(let k=0;k<Fs.length;k++)for(let l=0;l<n;l++){
     const direct=Fs[k].reduce((s,a,j)=>add(s,mul(a,mul(xp[pop(j&~l)],yp[pop(j&l)]))),zero);
     ck(eq(direct,weights[k][l]),"independent direct label evaluation");evalCrossChecks++;
   }
   // A label evaluation over GF(2) is a matrix with one row per
   // numerator coefficient. Preserve raw rows, pivot bases and XOR
   // certificates for the implication ker(E_label) subset ker(E_0).
   const labels=[];
   for(let l=0;l<n;l++){
     const raw=[];
     for(let k=0;k<2;k++)for(let j=0;j<=Math.max(...weights.map(v=>deg(v[l][k])));j++){
       let a=0n;for(let i=0;i<dim;i++)if(bit(weights[i][l][k],j))a|=1n<<BigInt(i);
       if(a)raw.push(a);
     }
     const rs=new Map(),comb=new Map();
     for(let i=0;i<raw.length;i++){
       let a=raw[i],src=1n<<BigInt(i);
       while(a){const k=deg(a),r=rs.get(k);if(r===undefined){rs.set(k,a);comb.set(k,src);break;}a^=r;src^=comb.get(k);}
     }
     labels.push({l,raw,rs,comb});
     evalRanks++;
   }
   const eqRows=[...labels[0].rs.values()];
   const certs=[];
   for(const s of labels){
     const rec=[];
     for(const row of eqRows){
       let a=row,src=0n;
       while(a){const k=deg(a),p=s.rs.get(k);ck(p!==undefined,"equal-evaluation dominance fails at "+N+"/"+t+"/"+s.l);a^=p;src^=s.comb.get(k);}
       const indices=s.raw.map((_,i)=>i).filter(i=>bit(src,i));
       ck(indices.reduce((v,i)=>v^s.raw[i],0n)===row,"independent XOR inclusion certificate");
       rec.push(indices);inclusionChecks++;
     }
     certs.push({label:s.l,rank:s.rs.size,rows:s.raw.map(hex),combination_indices:rec});
   }
   const rank=eqRows.length,count=(1n<<BigInt(dim))-(1n<<BigInt(dim-rank));
   let brute=null;
   if(dim<=16){
     brute=0;
     for(let j=0;j<2**dim;j++){
       const a=BigInt(j);
       const all=labels.every(s=>[...s.rs.values()].some(r=>par(r&a)));
       const equal=eqRows.some(r=>par(r&a));
       ck(all===equal,"exhaustive all-label test");
       if(all)brute++;enumerated++;
     }
     ck(BigInt(brute)===count,"count formula");
   }
   const hist={},byHamming={};
   for(const s of labels){
     hist[s.rs.size]=(hist[s.rs.size]||0)+1;
     const h=pop(s.l),a=byHamming[h]||[];
     if(!a.includes(s.rs.size))a.push(s.rs.size);byHamming[h]=a;
   }
   // Record the independent numerator values of E_0, for future
   // symbolic evaluation-model work. This is distinct from row rank.
   const valPiv=new Map(),valueBasis=[];
   for(const a of weights.map(v=>v[0])){
     ck(deg(a[0])<128&&deg(a[1])<128,"value pack stride");
     if(insert(valPiv,a[0]|(a[1]<<128n)))valueBasis.push(enc(a));
   }
   ck(valueBasis.length===rank,"row/column rank agreement");
   return {N,twist:t?"P":"O",h,unknowns:n*m,nonzero_rows:rows.length,rank:piv.size,dimension:dim,
     basis:basis.map(hex),rr_numerator_basis:B.map(enc),equal_rank:rank,equal_rows:eqRows.map(hex),equal_numerator_image_basis:valueBasis,
     full_weight_count:count.toString(),total_sections:(1n<<BigInt(dim)).toString(),brute_count:brute,rank_histogram:hist,rank_by_hamming:byHamming,
     labels:certs};
 }
 const cases=[2,4,6,8].flatMap(n=>[0,1].map(t=>solve(n,t)));
 for(const s of cases){const m=s.N/2,expected=s.twist==="O"?Math.floor(m/2):Math.ceil(m/2);
   ck(s.equal_rank===expected,"bounded equal-rank law");
 }
 return {status:"PASS",field:"F2[x,y]/(y^2+xy+x^3+1)",encoding:"binary polynomial pair A(x)+B(x)y, hex bit i is coefficient of x^i; coordinate numerators have common denominator x",
   cases,axisRows,nullspaceChecks,coordinateChecks,evalCrossChecks,evalRanks,inclusionChecks,enumerated};
}
console.log(JSON.stringify(run(),null,2));
