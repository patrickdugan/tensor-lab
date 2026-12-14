// Independent rank witness replay in standard-set coordinates, Node >=18.
import {readFileSync} from 'node:fs';
function verify(e,c,parent){
 const ck=(b,m)=>{if(!b)throw Error(m)};
 const n=20,limit=1<<n;
 // Independent standard-set census: generate combinations recursively.
 const standard=Array.from({length:7},()=>[]);
 const rec=(s,start,word)=>{
   standard[s].push(word);
   if(s===6)return;
   for(let i=Math.max(start,2*(s+1)-1);i<n;i++)rec(s+1,i+1,word|(1<<i));
 };
 rec(0,0,0);
 for(const a of standard)a.sort((u,v)=>u-v);
 ck(JSON.stringify(standard.map(a=>a.length))===JSON.stringify(e.standardCounts),"standard census");
 const sets=standard.map(a=>new Set(a));
 const pop=a=>{let p=0;while(a){a&=a-1;p++;}return p;};
 const low=a=>(a&(-a)).toString(2).length-1;
 const ins=(p,a)=>{while(a){const i=low(a),v=p.get(i);if(v===undefined){p.set(i,a);return true;}a^=v;}return false;};
 const parity=a=>{let p=0;while(a){a&=a-1n;p^=1;}return p;};
 const C=Array.from({length:n+1},()=>Array(n+1).fill(0));
 C[0][0]=1;
 for(let a=1;a<=n;a++)for(let j=0;j<=a;j++)C[a][j]=(C[a-1][j]??0)^(C[a-1][j-1]??0);
 const cp=(a,b)=>a<0||b<0||b>a?0:C[a][b];
 const exactChoose=(n,k)=>{if(k<0||k>n)return 0;let r=1;for(let i=1;i<=k;i++)r=r*(n+1-i)/i;return r;};
 // Recompute the triangular expansion without Lucas's theorem or the
 // generator's explicit Newton coefficient formula. Solve the unit
 // triangular Pascal system from overlap-class counts.
 const moments=k=>k===10?[[0,1],[1,3],[2,3,4,5]]:Array.from({length:Math.min(k,6)+1},(_,l)=>[l]);
 const cutoff=k=>k===10?5:Math.min(k,6);
 const tables={};let coefficientChecks=0;
 for(const k of [0,2,4,6,8,10]){
   tables[k]=Array.from({length:7},(_,s)=>moments(k).map(ls=>{
     const vals=[];
     for(let j=0;j<=Math.min(s,k);j++){
       let a=0;for(const l of ls)for(let h=0;h<=l;h++)a^=cp(j,h)*cp(k-j,l-h)*cp(n-s-l+h,6-s-l+h);
       vals.push(a);
     }
     const coef=[];
     for(let j=0;j<vals.length;j++){
       let v=vals[j];for(let h=0;h<j;h++)v^=coef[h]*cp(j,h);
       coef.push(v);coefficientChecks++;
     }
     ck(coef.slice(cutoff(k)+1).every(x=>x===0),"degree cutoff");
     return coef.reduce((a,b,i)=>a|(b<<i),0);
   }));
 }
 ck(JSON.stringify(tables)===JSON.stringify(e.coefficientMasks),"coefficient masks");
 const levels=[...standard[3],...standard[4]],index=new Map(levels.map((S,i)=>[S,i]));
 ck(levels.length===e.residual.dimension,"residual basis");
 function lowColumn(kind,S){
   let a=0n;
   for(let T=S;;T=(T-1)&S){
     const h=pop(T),i=index.get(T);
     if(i!==undefined&&(kind===0||kind===1&&h===3||kind===2&&h===4))a|=1n<<BigInt(i);
     if(!T)break;
   }return a;
 }
 const r=new Map(),seen=new Set();
 let lowerChecks=0,upperChecks=0,crossChecks=0;
 for(const [kind,S] of c.residualLower){
   ck([0,1,2].includes(kind)&&sets[kind===0?5:6].has(S),"valid lower witness");
   const key=kind+"/"+S;ck(!seen.has(key),"duplicate lower witness");seen.add(key);
   ck(ins(r,lowColumn(kind,S)),"lower independent");lowerChecks++;
 }
 const nullp=new Map(),nulls=[],seenN=new Set();
 for(const [kind,U] of c.residualNull){
   ck([0,1,2].includes(kind)&&sets[kind===0?2:1].has(U),"valid null type");
   const key=kind+"/"+U;ck(!seenN.has(key),"duplicate null witness");seenN.add(key);
   let v=0n;for(let i=0;i<levels.length;i++){
     const T=levels[i];if((T&U)===U&&(kind===0||kind===1&&pop(T)===3||kind===2&&pop(T)===4))v|=1n<<BigInt(i);
   }
   ck(ins(nullp,v),"null independent");nulls.push(v);upperChecks++;
   // The six cases are exactly the universal subset counting identities.
   for(const s of [5,6]){
     const v3=kind===2?0:cp(s-pop(U),3-pop(U)),v4=kind===1?0:cp(s-pop(U),4-pop(U));
     ck(s===6?v3===0&&v4===0:(v3^v4)===0,"universal null parity identity");
   }
 }
 // For every selected lower generator check every selected null via
 // the actual reconstructed columns, rather than the counting formula.
 for(const [kind,S] of c.residualLower){const v=lowColumn(kind,S);for(const a of nulls){ck(!parity(a&v),"lower/upper orthogonality");crossChecks++;}}
 ck(r.size===4467&&nullp.size===188&&r.size+nullp.size===levels.length,"residual rank sandwich");
 // Replay all the middle lower witnesses in a different basis ordering:
 // descending numeric masks within degrees, with lowest-bit elimination.
 const basis10=standard.slice(0,6).flatMap(a=>a.slice().reverse()),idx10=new Map(basis10.map((a,i)=>[a,i]));
 const mid=new Map(),midSeen=new Set();let middleChecks=0;
 for(const [l,S] of c.middleLower){
   const s=pop(S),key=l+"/"+S;
   ck(s<=6&&sets[s].has(S)&&l>=0&&l<3&&!midSeen.has(key),"middle witness");midSeen.add(key);
   const mask=tables[10][s][l];let a=0n;
   for(let T=S;;T=(T-1)&S){const j=idx10.get(T);if(j!==undefined&&(mask>>pop(T)&1))a|=1n<<BigInt(j);if(!T)break;}
   ck(ins(mid,a),"middle independent");middleChecks++;
 }
 ck(mid.size===exactChoose(19,5)&&mid.size===e.middle.rank,"middle upper and lower match");
 // Bind block ranks to the analytic pure-level decomposition. In both
 // exceptional slices every projection to levels 3,4 is one of the
 // three residual generators, and each of those occurs.
 for(const k of [4,8]){
   const projs=[];
   for(let s=0;s<=6;s++)for(const m of tables[k][s])if(m&24)projs.push([s,m&24,m]);
   ck(projs.every(([s,p,m])=>m===p&&(s===5&&p===24||s===6&&(p===8||p===16))),"residual projections");
   ck(projs.some(a=>a[0]===5&&a[1]===24)&&projs.some(a=>a[0]===6&&a[1]===8)&&projs.some(a=>a[0]===6&&a[1]===16),"all residual generators");
   ck(tables[k][5].includes(1)&&tables[k][1].some(m=>m===2||m===3)&&tables[k][2].some(m=>m===4||m===5),"all low degrees");
   if(k===8)ck(tables[k][5].includes(32)&&tables[k][6].includes(64),"all high degrees");
 }
 ck([0,1,2].every(s=>cp(6-s,2-s)===1),"pair raising map invertible diagonal");
 const ranks=[1,190,1+19+170+r.size,38760,1+19+170+r.size+10659+23256,mid.size];
 const total=ranks.reduce((a,b)=>a+b,0),raw=parent.rawDimension,previous=parent.compressedVariables;
 ck(ranks.every((v,i)=>v===e.fullRanks[i].rank),"structural block ranks");
 ck(total===e.exactGlobalRank&&raw===e.rawDimension&&previous===e.previousSample&&raw-total===e.kernelDimension&&previous-total===e.additionalReduction,"global arithmetic");
 return {status:"PASS",independentCoefficientEntries:coefficientChecks,residualLower:lowerChecks,residualUpper:upperChecks,actualOrthogonalityChecks:crossChecks,middleLower:middleChecks,blockRanks:ranks,globalRank:total,kernelDimension:raw-total};
}
const read=name=>JSON.parse(readFileSync(new URL(name,import.meta.url),"utf8"));
console.log(JSON.stringify(verify(read("evidence.json"),read("rank-certificates.json"),read("../shtuka-tensor-17/evidence.json")),null,2));
