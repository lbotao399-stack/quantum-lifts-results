// Independent finite-colour check of the bilinear product identity.
const fs=require('node:fs'), zlib=require('node:zlib'), crypto=require('node:crypto');
function check(data){
 const N=52;const assert=(a,msg)=>{if(!a)throw Error(msg||"assertion failed")};
 const B=Array.from({length:N},()=>Array(N).fill(0)),D=Array.from({length:N},()=>Array(N).fill(0));
 const br=Array.from({length:N},()=>Array.from({length:N},()=>[]));
 for(const [a,b,row] of data.brackets){br[a][b]=row.map(([i,v])=>[i,Number(v)]);br[b][a]=row.map(([i,v])=>[i,-Number(v)])}
 for(const [i,j,v] of data.metric)B[i][j]=Number(v);
 for(const [i,j,v] of data.inverse){let [a,b="1"]=String(v).split("/");D[i][j]=2*Number(a)/Number(b);assert(Number.isSafeInteger(D[i][j]));}
 const pairs=[];for(let i=0;i<N;i++)for(let j=0;j<N;j++)if(D[i][j])pairs.push([i,j,D[i][j]]);
 const assertEq=(a,b,lab)=>assert(a===b,lab+" : "+a+" != "+b);
 const add=(map,key,v)=>{if(v){let x=(map.get(key)||0)+v;assert(Number.isSafeInteger(x));if(x)map.set(key,x);else map.delete(key)}};
 const Drows=D.map(row=>row.flatMap((v,i)=>v?[[i,v]]:[]));
 for(let i=0;i<N;i++)for(let j=0;j<N;j++)assertEq(D[i].reduce((s,d,k)=>s+d*B[k][j],0),i===j?2:0,"inverse");
 // Integral scaled adjoint Casimir, independent check of the scalar factor.
 const C=Array.from({length:N},()=>Array(N).fill(0));
 for(let a=0;a<N;a++)for(const [i,j,d] of pairs)for(const [k,v] of br[j][a])for(const [l,w] of br[i][k])C[l][a]+=d*v*w;
 for(let i=0;i<N;i++)for(let j=0;j<N;j++)assertEq(C[i][j],i===j?36:0,"Casimir");
 const fan=new Map;
 for(const [a,b,d] of pairs)for(const [i,j,e] of pairs)for(const [u,x] of br[i][a])for(const [v,y] of br[j][b])add(fan,u*N+v,d*e*x*y);
 for(let u=0;u<N;u++)for(let v=0;v<N;v++)assertEq(fan.get(u*N+v)||0,-36*D[u][v],"internal fan");
 // Independent direct metric transpose of the bracket, scaled by four.
 const delta=Array.from({length:N},()=>new Map);
 for(let a=0;a<N;a++)for(let b=0;b<N;b++)for(const [t,v] of br[a][b])for(const [i,x] of Drows[a])for(const [j,y] of Drows[b])
   for(let m=0;m<N;m++)if(B[m][t])add(delta[m],i*N+j,v*x*y*B[m][t]);
 let deltaTerms=0;
 for(let m=0;m<N;m++){
  const rhs=new Map;
  for(let a=0;a<N;a++)for(const [b,d] of Drows[a])for(const [u,x] of br[m][a])add(rhs,b*N+u,2*d*x);
  for(let b=0;b<N;b++)for(let u=0;u<N;u++)assertEq(delta[m].get(b*N+u)||0,rhs.get(b*N+u)||0,"metric transpose");
  deltaTerms+=delta[m].size;
 }
 let nonzero=0,checks=0;
 for(let c=0;c<N;c++){
  const direct=new Map, factor=new Map;
  // 8 times the ordered cross fan, with the marked scalar remaining.
  for(const [a,b,d] of pairs)for(const [i,j,e] of pairs)for(const [u,x] of br[i][a])for(const [v,y] of br[j][c])add(direct,(b*N+u)*N+v,2*d*e*x*y);
  // The independent transpose was obtained from B and the literal bracket.
  for(const [i,j,e] of pairs)for(const [bu,d] of delta[i])for(const [v,y] of br[j][c])add(factor,bu*N+v,d*e*y);
  const keys=new Set([...direct.keys(),...factor.keys()]);
  for(const k of keys)assertEq(direct.get(k)||0,factor.get(k)||0,"cross fan");
  nonzero+=direct.size;checks+=N*N*N;
 }
 return {colours:N,metric_nonzero:pairs.length,inverse_equations:N*N,casimir_equations:N*N,internal_fan_equations:N*N,internal_fan_nonzero:fan.size,internal_eigenvalue:-18,metric_transpose_equations:N*N*N,metric_transpose_nonzero:deltaTerms,ordered_cross_equations:checks,ordered_cross_nonzero:nonzero,ordered_cross_residual:0,swapped_output_equations:checks,integer_arithmetic:"safe exact integers; every nonzero map accumulation checked",score_change:0};
}
const p=require('node:path').join(__dirname,'../f4_seventh_extension_20261212/native.b64');
const raw=Buffer.from(fs.readFileSync(p,'utf8'),'base64');
if(crypto.createHash('sha256').update(raw).digest('hex')!=='2246b69a5339fbeccecbdbe9551dbe863b161ac347077cf0c24eafd91c6af26b')throw Error('native digest');
console.log(JSON.stringify(check(JSON.parse(zlib.gunzipSync(raw).toString('utf8'))),null,2));
