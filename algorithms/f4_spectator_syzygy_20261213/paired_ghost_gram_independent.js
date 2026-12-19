// Independent exact native ghost Gram computation, no cochain projection.
const fs=require('node:fs'),zlib=require('node:zlib'),crypto=require('node:crypto'),path=require('node:path');
function nativeGram(data,cert,labels){
 const assert=(x,s)=>{if(!x)throw Error(s)},N=52,B=Array.from({length:N},()=>Array(N).fill(0n)),br=Array.from({length:N},()=>Array.from({length:N},()=>[]));
 for(const [i,j,x] of data.metric)B[i][j]=BigInt(x);
 for(const [i,j,row] of data.brackets){br[i][j]=row.map(([k,x])=>[k,x]);br[j][i]=row.map(([k,x])=>[k,-x]);}
 const cart=Array.from({length:N},(_,i)=>Array.from({length:4},(_,h)=>br[h][i].find(x=>x[0]===i)?.[1]||0));
 const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
 const weight=cart.map(v=>data.raising.map((e,i)=>{let h=Array(4).fill(0);for(const [k,x] of br[e][data.lowering[i]])h[k]=x;let n=2*dot(h,v),d=dot(h,cart[e]);assert(n%d===0,"weight");return n/d;}));
 const plus=(a,b)=>a.map((x,i)=>x+b[i]),minus=(a,b)=>a.map((x,i)=>x-b[i]),key=a=>a.join(","),wkey=w=>w.reduce((n,x)=>n*N+x,0),wdecode=(n,k)=>{let a=[];for(let i=0;i<k;i++){a.unshift(n%N);n=Math.floor(n/N);}assert(!n,"word");return a;},base=N**4,pkey=(u,v)=>u*base+v;
 const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b){let t=a%b;a=b;b=t;}return a;};
 const Q=(a,b=1n)=>{assert(b!==0n,"den");if(!a)return [0n,1n];let g=gcd(a,b);return b<0n?[-a/g,-b/g]:[a/g,b/g];};
 const qa=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),qm=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),qn=a=>[-a[0],a[1]],qd=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),qi=x=>[BigInt(x),1n],qz=qi(0),qs=a=>a[1]===1n?String(a[0]):`${a[0]}/${a[1]}`,qparse=x=>{let [a,b="1"]=String(x).split("/");return Q(BigInt(a),BigInt(b));};
 const add=(z,k,v)=>{if(v){let x=(z.get(k)||0n)+v;if(x)z.set(k,x);else z.delete(k);}},addq=(z,k,v)=>{if(v[0]){let x=qa(z.get(k)||qz,v);if(x[0])z.set(k,x);else z.delete(k);}};
 const sign=w=>{let s=1;for(let i=0;i<w.length;i++)for(let j=i+1;j<w.length;j++){if(w[i]===w[j])return [[],0];if(w[i]>w[j])s=-s;}return [w.slice().sort((a,b)=>a-b),s];};
 const groups=new Map;
 for(let a=0;a<N;a++)for(let b=a+1;b<N;b++)for(let c=b+1;c<N;c++)for(let d=c+1;d<N;d++){let w=[a,b,c,d],v=key(plus(plus(weight[a],weight[b]),plus(weight[c],weight[d])));if(!groups.has(v))groups.set(v,[]);groups.get(v).push(wkey(w));}
 const theta=data.longest_weyl.map(([i,s])=>[i,-Number(s)]),mirror=w=>{let [u,s]=sign(w.map(i=>theta[i][0]));for(const i of w)s*=theta[i][1];return [u,s];};
 const metricCache=new Map;
 function wedgeMetric(a,b){let k=`${a.join(".")}/${b.join(".")}`;if(metricCache.has(k))return metricCache.get(k);let x=0n;if(!a.length)x=1n;else for(let j=0;j<b.length;j++){let v=B[a[0]][b[j]];if(v)x+=v*(j%2?-1n:1n)*wedgeMetric(a.slice(1),b.filter((_,i)=>i!==j));}metricCache.set(k,x);return x;}
 const mk=w=>w.reduce((s,i)=>s+2**i,0);
 const results=[];
 for(const label of labels){
  const t=label.split("").map(Number),record=cert.records.find(x=>key(x.weight)===key(t)),k=record.kernel_dim,pairs=[];
  for(const [w,us] of groups){let vs=groups.get(key(minus(t,w.split(",").map(Number))))||[];for(const u of us)for(const v of vs)pairs.push(pkey(u,v));}
  pairs.sort((a,b)=>a-b);const words=pairs.map(p=>[wdecode(Math.floor(p/base),4),wdecode(p%base,4)]),rows=new Map;
  const push=(a,j,v)=>{if(v){if(!rows.has(a))rows.set(a,new Map);add(rows.get(a),j,BigInt(v));}};
  for(let n=0;n<pairs.length;n++){let [u,v]=words[n],U=wkey(u),V=wkey(v);
   for(const e of data.raising)for(let side=0;side<2;side++){let a=side?v:u,b=side?U:V;for(let i=0;i<4;i++)for(const [c,x] of br[e][a[i]]){let w=a.slice();w[i]=c;let [z,s]=sign(w);if(s)push(`R,${e},${side?b:wkey(z)},${side?wkey(z):b}`,n,s*x);}}
   for(let side=0;side<2;side++){let a=side?v:u,b=side?U:V;for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){let rem=a.filter((_,h)=>h!==i&&h!==j),s=(i+j-1)%2?-1:1;for(const [c,x] of br[a[i]][a[j]])push(`P,${side},${c},${wkey(rem)},${b}`,n,s*x);}}
   for(let i=0;i<4;i++){let a=u[i],ur=u.filter((_,h)=>i!==h);for(let j=0;j<4;j++){let vr=v.filter((_,h)=>j!==h),s=(i+j)%2?-1:1;for(const [c,x] of br[a][v[j]])push(`M,${c},${wkey(ur)},${wkey(vr)}`,n,s*x);}let [z,s]=sign([a,...v]);if(s)push(`S,${wkey(ur)},${wkey(z)}`,n,s*(i%2?-1:1));}
  }
  const originals=[...rows.values()].filter(r=>r.size),piv=new Map,normal=r=>{let g=0n;for(const x of r.values()){g=gcd(g,x);if(g===1n)break;}if(g>1n)for(const [i,x] of r)r.set(i,x/g);};
  const min=r=>{let i=Infinity;for(const j of r.keys())if(j<i)i=j;return i;};let eliminations=0;
  for(const row of originals.slice().sort((a,b)=>a.size-b.size)){let r=new Map(row);normal(r);while(r.size){let i=min(r),x=r.get(i);if(!piv.has(i)){piv.set(i,r);break;}let p=piv.get(i),y=p.get(i),g=gcd(x,y),a=y/g,b=x/g;for(const [j,v] of r)r.set(j,v*a);for(const [j,v] of p)add(r,j,-v*b);normal(r);eliminations++;}}
  const free=Array.from({length:pairs.length},(_,i)=>i).filter(i=>!piv.has(i));assert(free.length===k,`rank ${label} ${free.length} ${k}`);
  const ordered=[...piv.entries()].sort((a,b)=>b[0]-a[0]),raw=[];
  function rowval(row,v){let z=qz;for(const [j,x] of row)if(v.has(j))z=qa(z,qm(qi(x),v.get(j)));return z;}
  for(const f of free){let v=new Map([[f,qi(1)]]);for(const [i,r] of ordered){let x=qd(qn(rowval(r,v)),qi(r.get(i)));if(x[0])v.set(i,x);}assert(originals.every(r=>!rowval(r,v)[0]),"raw residual");raw.push(v);}
  const low=[11,12,18,42],contract=[];
  for(const v of raw){let z=new Map;for(const [i,x] of v){let [u,w]=words[i],m=wedgeMetric(low,u);if(m)addq(z,String(mk(w)),qm(x,qi(m)));}contract.push(z);}
  let A=record.pivot_masks.map((p,i)=>[...contract.map(z=>z.get(String(p))||qz),...Array.from({length:k},(_,j)=>qi(i===j?1:0))]);
  for(let i=0;i<k;i++){let j=A.findIndex((r,j)=>j>=i&&r[i][0]);assert(j>=i,"normalization");[A[i],A[j]]=[A[j],A[i]];let x=A[i][i];A[i]=A[i].map(y=>qd(y,x));for(let j=0;j<k;j++)if(i!==j){let x=A[j][i];A[j]=A[j].map((y,l)=>qa(y,qn(qm(x,A[i][l]))));}}
  const tensors=[],norms=[];
  for(let j=0;j<k;j++){let v=new Map,z=new Map;for(let i=0;i<k;i++){let x=A[i][k+j];for(const [l,y] of raw[i])addq(v,l,qm(x,y));for(const [l,y] of contract[i])addq(z,l,qm(x,y));}let expected=new Map(Object.entries(record.seed_rows).map(([p,r])=>[p,qparse(r[j])]).filter(([,x])=>x[0]));assert(z.size===expected.size&&[...z].every(([p,x])=>qs(x)===qs(expected.get(p)||qz)),"archive seeds");assert(originals.every(r=>!rowval(r,v)[0]),"normalized residual");let T=new Map([...v].map(([i,x])=>[pairs[i],x]));assert([...T].every(([p,x])=>qs(T.get(pkey(p%base,Math.floor(p/base)))||qz)===qs(x)),"symmetric ghost");tensors.push(T);norms.push(T.size);}
  const groupWeight=(w,neg)=>w.map(i=>key(weight[i].map(x=>neg?-x:x))).sort().join(";"),grouped=tensors.map(T=>{let G=new Map;for(const [p,x] of T){let u=wdecode(Math.floor(p/base),4),v=wdecode(p%base,4),k=groupWeight(u,false)+"/"+groupWeight(v,false);if(!G.has(k))G.set(k,[]);G.get(k).push([u,v,x]);}return G;});
  let checks=0,nonzero=0;
  const gram=tensors.map(T=>grouped.map(G=>{let z=qz;for(const [p,x] of T){let [u,s]=mirror(wdecode(Math.floor(p/base),4)),[v,t]=mirror(wdecode(p%base,4));for(const [a,b,y] of G.get(groupWeight(u,true)+"/"+groupWeight(v,true))||[]){let m=BigInt(s*t)*wedgeMetric(u,a)*wedgeMetric(v,b);checks++;if(m){nonzero++;z=qa(z,qm(qm(x,y),qi(m)));}}}return z;}));
  assert(gram.every((r,i)=>r.every((x,j)=>qs(x)===qs(gram[j][i]))),"Gram symmetry");
  const det=M=>{if(!M.length)return qi(1);return M[0].reduce((s,x,j)=>qa(s,qm(qi(j%2?-1:1),qm(x,det(M.slice(1).map(r=>r.filter((_,i)=>i!==j)))))),qz);};
  let minors=Array.from({length:k},(_,i)=>det(gram.slice(0,i+1).map(r=>r.slice(0,i+1))));assert(minors.every(x=>x[0]>0n),"positive gram");
  results.push({label,pair_words:pairs.length,original_equations:rows.size,nonzero_equations:originals.length,integer_row_eliminations:eliminations,rank:piv.size,columns:k,exact_raw_and_normalized_residuals:2*k*originals.length,all_archived_seed_columns_equal:true,nonzero_tensor_terms:norms,complete_gram:gram.map(r=>r.map(qs)),leading_minor_determinants:minors.map(qs),independent_determinant_pair_checks:checks,nonzero_determinant_pairs:nonzero,score_credit:0});
 }
 return results;
}
const raw=Buffer.from(fs.readFileSync(path.join(__dirname,'../f4_seventh_extension_20261212/native.b64'),'utf8'),'base64'),zip=fs.readFileSync(path.join(__dirname,'../f4_to80_20261213/data/exact.json.gz'));
const hash=x=>crypto.createHash('sha256').update(x).digest('hex');
if(hash(raw)!=='2246b69a5339fbeccecbdbe9551dbe863b161ac347077cf0c24eafd91c6af26b'||hash(zip)!=='c6c9808e23a8b6feb14a11ea3840e442848d9972502dcf5cb93f77f78c13e33e')throw Error('input hash');
const data=JSON.parse(zlib.gunzipSync(raw)),cert=JSON.parse(JSON.parse(zlib.gunzipSync(zip))['exact-kernels.json']);
console.log(JSON.stringify(nativeGram(data,cert,['1104','0024','0008','2006']),null,2));
