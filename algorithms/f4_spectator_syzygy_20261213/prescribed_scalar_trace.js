// Full native invariant matter-trace calculation; no cochain projection.
function verify(data,affine){
 const N=52,M=N*N,assert=(b,m)=>{if(!b)throw Error(m||"assertion")};
 const br=Array.from({length:N},()=>Array.from({length:N},()=>[])),B=Array.from({length:N},()=>Array(N).fill(0)),D=Array.from({length:N},()=>Array(N).fill(0));
 for(const [a,b,r] of data.brackets){br[a][b]=r;br[b][a]=r.map(([i,v])=>[i,-v])}
 for(const [i,j,v] of data.metric)B[i][j]=Number(v);
 for(const [i,j,v] of data.inverse){let [x,y="1"]=String(v).split("/");D[i][j]=2*Number(x)/Number(y);assert(Number.isInteger(D[i][j]))}
 const dp=D.map(r=>r.map((v,j)=>[j,v]).filter(([j,v])=>v)),bp=B.map(r=>r.map((v,j)=>[j,v]).filter(([j,v])=>v));
 for(let i=0;i<N;i++)for(let j=0;j<N;j++)assert(D[i].reduce((s,v,k)=>s+v*B[k][j],0)===(i===j?2:0),"metric");
 const add=(m,k,v)=>{if(v){let x=(m.get(k)||0n)+v;if(x)m.set(k,x);else m.delete(k)}},gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b){let t=a%b;a=b;b=t}return a},eq=(a,b)=>a.size===b.size&&[...a].every(([k,v])=>b.get(k)===v);
 const enc=(a,b,c)=>(a*N+b)*N+c,dec=t=>[Math.floor(t/M),Math.floor(t/N)%N,t%N],pair=(a,b)=>a*N+b;
 const sort3=(a,b,c)=>{if(a===b||a===c||b===c)return [0,0n];let s=1n;if(a>b){[a,b]=[b,a];s=-s}if(b>c){[b,c]=[c,b];s=-s}if(a>b){[a,b]=[b,a];s=-s}return [enc(a,b,c),s]};
 const put3=(m,a,b,c,v)=>{let [t,s]=sort3(a,b,c);add(m,t,v*s)};
 const delta=Array.from({length:N},()=>new Map);
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)for(const [k,z] of br[i][j])for(const [a,b] of bp[k])for(const [x,u] of dp[i])for(const [y,v] of dp[j])if(x!==y)add(delta[a],x<y?pair(x,y):pair(y,x),BigInt(z*b*u*v*(x<y?1:-1)));
 const split=Array.from({length:M},()=>new Map),merge=t=>{const [a,b,c]=dec(t),r=new Map;for(const [i,j,k] of [[a,b,c],[b,c,a],[c,a,b]])for(const [h,v] of br[i][j])add(r,pair(h,k),BigInt(v));return r};
 for(let a=0;a<N;a++)for(let b=0;b<N;b++)for(const [ij,z] of delta[a])put3(split[pair(a,b)],Math.floor(ij/N),ij%N,b,z);
 // Exact twice-Omega and ordinary two-leg quadratic Casimir.
 const om=Array.from({length:M},()=>new Map),C=Array.from({length:M},()=>new Map);
 for(let a=0;a<N;a++)for(let b=0;b<N;b++){let r=om[pair(a,b)];for(let i=0;i<N;i++)for(const [j,d] of dp[i])for(const [u,x] of br[i][a])for(const [v,y] of br[j][b])add(r,pair(u,v),BigInt(d*x*y));C[pair(a,b)]=new Map(r);add(C[pair(a,b)],pair(a,b),36n)}
 // F2 is twice the ordered symmetric fan. muN is 42336 times the first Ward particular tensor.
 const cart=[[0,0],[0,1],[1,0],[1,1]],fans=cart.map(([p,q])=>om.map(r=>(r.get(pair(p,q))||0n)+(r.get(pair(q,p))||0n)));
 const rowC=r=>C.map(col=>[...col].reduce((s,[j,v])=>s+v*r[j],0n));
 const alltrip=[];for(let a=0;a<N;a++)for(let b=a+1;b<N;b++)for(let c=b+1;c<N;c++)alltrip.push(enc(a,b,c));
 const mu= fans.map(f=>{let f1=rowC(f),f2=rowC(f1),w=f.map((v,j)=>-f2[j]+12n*f1[j]-392n*v),r=new Map;for(let t of alltrip){let v=[...merge(t)].reduce((s,[j,z])=>s+w[j]*z,0n);if(v)r.set(t,v)}return r});
 // The first Ward identity on all literal ordered inputs, four required output pairs.
 let muChecks=0;for(let k=0;k<4;k++)for(let j=0;j<M;j++){let v=[...split[j]].reduce((s,[t,z])=>s+z*(mu[k].get(t)||0n),0n);assert(v===42336n*fans[k][j],"native particular Ward identity");muChecks++}
 // Independent original lowest-line normalization: full literal lowering equations.
 const rawwt=Array.from({length:N},(_,a)=>Array.from({length:4},(_,h)=>br[h][a].find(([b])=>b===a)?.[1]||0));
 const wt=rawwt.map(w=>data.raising.map((e,i)=>{let r=br[e][data.lowering[i]],num=2*r.reduce((s,[j,v])=>s+w[j]*v,0),den=r.reduce((s,[j,v])=>s+rawwt[e][j]*v,0);assert(num%den===0);return num/den}));
 const tw=(t,ww)=>dec(t).reduce((a,i)=>a.map((v,j)=>v+ww[i][j]),[0,0,0,0]);
 function act(t,e){let x=dec(t),r=new Map;for(let i=0;i<3;i++)for(const [b,z] of br[e][x[i]]){let y=x.slice();y[i]=b;put3(r,...y,BigInt(z))}return r}
 function primitive(row){let g=0n;for(const v of row.values())g=gcd(g,v);if(g>1n)for(const [k,v] of row)row.set(k,v/g);return row}
 const labels=[[0,0,0,0],[0,0,0,2],[0,1,0,0],[2,0,0,0],[0,0,2,0]],dims=[1,324,1274,1053,19448],lowest=[],eig=[],cs=[],normal=[];
 const roots=rawwt.filter((w,i)=>i>=4&&w.find(x=>x!==0)>0),rho=roots.reduce((a,w)=>a.map((v,i)=>v+w[i]),[0,0,0,0]);
 for(let h=0;h<5;h++){
  let mon=alltrip.filter(t=>tw(t,wt).every((v,i)=>v===-labels[h][i])),rows=new Map;
  for(let j=0;j<mon.length;j++)for(let e of data.lowering)for(const [t,z] of act(mon[j],e)){let k=e*N*M+t;if(!rows.has(k))rows.set(k,new Map);add(rows.get(k),j,z)}
  let piv=new Map;
  for(const original of rows.values()){
   let r=primitive(new Map(original));while(r.size){let j=Math.min(...r.keys());if(!piv.has(j)){piv.set(j,r);break}let p=piv.get(j),a=r.get(j),b=p.get(j),g=gcd(a,b);for(const [k,v] of r)r.set(k,v*(b/g));for(const [k,v] of p)add(r,k,-v*(a/g));primitive(r)}
  }
  const free=mon.map((_,j)=>j).filter(j=>!piv.has(j));assert(free.length===1,"lowest line dimension "+h);
  let v=Array(mon.length).fill(0n);v[free[0]]=1n;for(const j of [...piv.keys()].sort((a,b)=>b-a)){let r=piv.get(j),a=r.get(j),s=-[...r].reduce((z,[k,x])=>z+(k===j?0n:x*v[k]),0n),scale=(a<0n?-a:a)/gcd(a,s);if(scale!==1n){v=v.map(x=>x*scale);s*=scale}assert(s%a===0n);v[j]=s/a}
  let g=v.reduce(gcd,0n);v=v.map(x=>x/g);assert(v[free[0]]>0n);for(const r of rows.values())assert([...r].reduce((s,[j,z])=>s+z*v[j],0n)===0n,"lowering residual");
  let l=new Map(mon.map((t,j)=>[t,v[j]]).filter(([t,z])=>z)),image=new Map;for(const [t,z] of l)for(const [ab,y] of merge(t))for(const [u,x] of split[ab])add(image,u,z*y*x);
  let [t,z]=l.entries().next().value,lambda=(image.get(t)||0n);assert(lambda%z===0n);lambda/=z;assert(eq(image,new Map([...l].map(([t,z])=>[t,z*lambda]).filter(([t,z])=>z))),"split transpose eigenvalue");
  let w=tw(t,rawwt),cas=w.reduce((s,x,i)=>s+w.reduce((z,y,j)=>z+x*D[i][j]*(y-rho[j]),0),0);assert(cas%2===0);cas/=2;
  lowest.push(l);eig.push(lambda);cs.push(BigInt(cas));normal.push({label:labels[h],weight_space:mon.length,lowering_rows:rows.size,rank:piv.size,lowest_terms:l.size,free_word:dec(mon[free[0]]),split4_merge_eigenvalue:String(lambda),casimir:cas});
 }
 assert(eig.slice(0,4).every(x=>x!==0n)&&eig[4]===0n&&new Set(cs.slice(0,4).map(String)).size===4,"branch support");
 const literalMasks=["402653192","1152921505680982016","2305843009213700097"],rel=[-1033n,-127008n,28665n];
 const rowwords=literalMasks.map((s,h)=>{let m=BigInt(s);assert(Number(m>>60n)===h);m&=(1n<<52n)-1n;let w=[];for(let i=0;i<N;i++)if(m>>BigInt(i)&1n)w.push(i);assert(w.length===3);return w});
 const lowvals=rowwords.map((w,h)=>lowest[h].get(enc(...w))||0n);assert(lowvals.every(x=>x!==0n),"literal normalizations");
 assert(affine.literal_value_basis.length===3&&affine.restricted_old_value_map_rank===2);
 // Four explicit invariant scalar matter inputs; source 16*I_m, formed from the
 // whole inverse metric, the bracket transpose, and ordinary Casimir powers.
 let I=new Map;for(let a=0;a<N;a++)for(let b=0;b<N;b++)for(const [c,u] of dp[a])for(const [d,v] of dp[b])for(const [t,z] of split[pair(c,d)])add(I,t*M+pair(a,b),BigInt(u*v)*z);
 const output=[];
 for(let m=0;m<4;m++){
  let R=Array.from({length:4},()=>new Map),direct=0n;
  for(const [key,z] of I){let t=Math.floor(key/M),ab=key%M,a=Math.floor(ab/N),b=ab%N,x=dec(t);
   for(let k=0;k<4;k++){
    let val=3n*fans[k][ab],v=val*(mu[3-k].get(t)||0n);add(R[k],t,z*val);
    for(let i=0;i<3;i++){let y=x.slice();y[i]=b;let [s,sign]=sort3(...y),f=fans[k][pair(a,x[i])]*sign;v+=f*(mu[3-k].get(s)||0n);add(R[k],s,z*f)}
    direct+=z*v*(k===0||k===3?1n:-1n)
   }
  }
  let check=0n;for(let k=0;k<4;k++)for(const [t,z] of R[k])check+=z*(mu[3-k].get(t)||0n)*(k===0||k===3?1n:-1n);
  assert(check===direct&&eq(R[1],R[2]),"independent accumulated fan contraction");
  output.push({power:m,source_terms:I.size,remaining_triple_terms:R.map(r=>r.size),cartan_coefficient_numerator:String(direct)});
  if(m<3){let J=new Map;for(const [key,z] of I){let t=Math.floor(key/M),ab=key%M;for(const [cd,v] of C[ab])add(J,t*M+cd,z*v)}I=J}
 }
 // Fraction-free Vandermonde solve; rational values up to ONE common nonzero scale.
 const Q=(a,b=1n)=>{assert(b!==0n);if(b<0n){a=-a;b=-b}let g=gcd(a,b);return [a/g,b/g]},plus=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),str=a=>a[1]===1n?String(a[0]):a.join("/");
 const T=output.map(({power:m,cartan_coefficient_numerator:v})=>[...dims.slice(0,4).map((d,h)=>Q(BigInt(d)*eig[h]*cs[h]**BigInt(m))),Q(BigInt(v))]);
 const original=T.map(r=>r.slice());for(let j=0;j<4;j++){let k=T.findIndex((r,i)=>i>=j&&r[j][0]!==0n);assert(k>=j);[T[j],T[k]]=[T[k],T[j]];let a=T[j][j];T[j]=T[j].map(v=>div(v,a));for(let i=0;i<4;i++)if(i!==j){let a=T[i][j];T[i]=T[i].map((v,k)=>plus(v,neg(mul(a,T[j][k]))))}}
 let a=T.map(r=>r[4]);for(let r of original)assert(plus(r.slice(0,4).reduce((s,x,i)=>plus(s,mul(x,a[i])),Q(0n)),neg(r[4]))[0]===0n);
 let values=lowvals.map((x,h)=>mul(Q(x),a[h])),test=values.reduce((s,v,h)=>plus(s,mul(Q(rel[h]),v)),Q(0n));
 return {scope:"actual old scalar compatibility up to one common nonzero normalization; invariant literal source traces, no projection",native_metric_checks:N*N,particular_ward_checks:muChecks,lowest_lines:normal,literal_value_words:rowwords,literal_lowest_coefficients:lowvals.map(String),trace_matrix:original.map(r=>r.slice(0,4).map(str)),invariant_sources:output,branch_values_common_scale:a.map(str),literal_prescribed_values_common_scale:values.map(str),compatibility_primitive_relation:rel.map(String),compatibility_common_scale:str(test),compatibility_zero:test[0]===0n,score_credit:0};
}
const fs=require('node:fs'),zlib=require('node:zlib'),crypto=require('node:crypto'),path=require('node:path');
const raw=Buffer.from(fs.readFileSync(path.join(__dirname,'../f4_seventh_extension_20261212/native.b64'),'utf8'),'base64');
if(crypto.createHash('sha256').update(raw).digest('hex')!=='2246b69a5339fbeccecbdbe9551dbe863b161ac347077cf0c24eafd91c6af26b')throw Error('native digest');
const affine=JSON.parse(fs.readFileSync(path.join(__dirname,'old-affine-matter-review.json'),'utf8'));
console.log(JSON.stringify(verify(JSON.parse(zlib.gunzipSync(raw).toString('utf8')),affine),null,2));
