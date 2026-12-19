function verify(data){
 const N=52,assert=(x,m)=>{if(!x)throw Error(m)},zero=[0,0,0,0],add=(a,b)=>a.map((v,i)=>v+b[i]),neg=a=>a.map(v=>-v),eq=(a,b)=>a.every((v,i)=>v===b[i]),z=a=>eq(a,zero),key=a=>a.join(",");
 const br=Array.from({length:N},()=>Array.from({length:N},()=>[])),B=Array.from({length:N},()=>Array(N).fill(0)),D=Array.from({length:N},()=>Array(N).fill(0));
 for(const [a,b,row] of data.brackets){br[a][b]=row;br[b][a]=row.map(([i,x])=>[i,-x])}
 for(const [a,b,v] of data.metric)B[a][b]=Number(v);
 for(const [a,b,v] of data.inverse){let [x,y="1"]=String(v).split("/");D[a][b]=2*Number(x)/Number(y);assert(Number.isInteger(D[a][b]),"inverse denominator")}
 let metricChecks=0;for(let i=0;i<N;i++)for(let j=0;j<N;j++){let s=0;for(let k=0;k<N;k++)s+=D[i][k]*B[k][j];assert(s===(i===j?2:0),"inverse");metricChecks++}
 let wt=Array.from({length:N},(_,a)=>Array.from({length:4},(_,h)=>br[h][a].find(([b])=>b===a)?.[1]||0));
 let roots=new Map(wt.map((w,i)=>[key(w),i]).filter(([w,i])=>i>=4)),positive=wt.map((w,i)=>i>=4&&(w.find(v=>v!==0)||0)>0?i:-1).filter(i=>i>=0),rho2=positive.reduce((a,i)=>add(a,wt[i]),zero);
 let bil=(u,v)=>u.reduce((s,x,i)=>s+v.reduce((t,y,j)=>t+x*y*D[i][j],0),0),height=w=>bil(w,rho2);
 let E=positive.map(e=>[e,roots.get(key(neg(wt[e]))),D[e][roots.get(key(neg(wt[e])))]]);
 assert(E.length===24&&E.every(([e,f,d])=>height(wt[e])>0&&f>=4&&d!==0),"positive roots");
 let top=wt.reduce((a,v,i)=>height(v)>height(wt[a])?i:a,0),bottom=roots.get(key(neg(wt[top]))),lowest=wt[bottom];assert(B[bottom][top]!==0,"extremal metric");
 let den2=w=>36-bil(w,add(w,neg(rho2)));
 let adjMemo=new Map;function adj(a,b){let k=a*N+b;if(adjMemo.has(k))return adjMemo.get(k);let v=0;if(z(add(wt[a],wt[b]))){
  if(a===bottom)v=B[a][b];else if(height(wt[a])>height(lowest)&&den2(wt[a])>0){let n=0;for(let [e,f,d] of E)for(let [i,x] of br[f][a])for(let [j,y] of br[e][b])n-=2*d*x*y*adj(i,j);let den=den2(wt[a]);assert(n%den===0,"adj denominator");v=n/den}
 }adjMemo.set(k,v);return v}
 let adjN=0;for(let a=0;a<N;a++)for(let b=0;b<N;b++){assert(adj(a,b)===B[a][b],"adjoint value");if(B[a][b])adjN++}
 // Entire exterior square, literal bracket pairing; no selection of native cochains.
 const words=[],ids=Array.from({length:N},()=>Array(N).fill(-1));for(let a=0;a<N;a++)for(let b=a+1;b<N;b++){ids[a][b]=words.length;words.push([a,b])}
 const W=words.map(([a,b])=>add(wt[a],wt[b])),C=words.map(([a,b])=>br[a][b]),M=words.length;
 const actions=Array.from({length:N},()=>Array(M));function action(a,i){let result=actions[a][i];if(result!==undefined)return result;let [x,y]=words[i],m=new Map;function ins(u,v,c){if(u===v)return;let j=u<v?ids[u][v]:ids[v][u];m.set(j,(m.get(j)||0)+(u<v?c:-c))}
 for(let [u,c] of br[a][x])ins(u,y,c);for(let [v,c] of br[a][y])ins(x,v,c);result=[...m].filter(([j,c])=>c!==0);actions[a][i]=result;return result}
 const pair=(i,j)=>{let r=0;for(let [u,x] of C[i])for(let [v,y] of C[j])r+=x*y*B[u][v];return r};
 const evalB=(i,a)=>C[i].reduce((s,[u,x])=>s+x*B[u][a],0);
 let memo=new Map,zeroWeightChecks=0,nonzero=0,baseChecks=0;
 function rec(i,j){let k=i*M+j;if(memo.has(k))return memo.get(k);let w=W[i],v=0;if(z(add(w,W[j]))){
   if(eq(w,lowest)){let n=evalB(i,top)*evalB(j,bottom);assert(n%B[bottom][top]===0,"base denominator");v=n/B[bottom][top];baseChecks++}
   else if(height(w)>height(lowest)&&den2(w)>0){let n=0;for(let [e,f,d] of E)for(let [a,x] of action(f,i))for(let [b,y] of action(e,j))n-=2*d*x*y*rec(a,b);let den=den2(w);assert(n%den===0,"exterior denominator");v=n/den}
 }memo.set(k,v);return v}
 for(let i=0;i<M;i++)for(let j=0;j<M;j++){let exact=pair(i,j);if(!z(add(W[i],W[j]))){assert(exact===0,"off-weight direct bracket value");continue}zeroWeightChecks++;let v=rec(i,j);assert(v===exact,"literal full exterior bracket pairing "+i+","+j);if(v)nonzero++}
 return {native_colours:N,metric_inverse_checks:metricChecks,adjoint_entries_checked:N*N,adjoint_nonzero:adjN,exterior_words:M,exterior_logical_pairs:M*M,exterior_weight_compatible_pairs:zeroWeightChecks,exterior_nonzero_pairs:nonzero,exterior_lowest_boundary_checks:baseChecks,exterior_recurrence_cache_entries:memo.size,score_change:0};
}
const fs=require('node:fs'),zlib=require('node:zlib'),crypto=require('node:crypto'),path=require('node:path');
const raw=Buffer.from(fs.readFileSync(path.join(__dirname,'../f4_seventh_extension_20261212/native.b64'),'utf8'),'base64');
if(crypto.createHash('sha256').update(raw).digest('hex')!=='2246b69a5339fbeccecbdbe9551dbe863b161ac347077cf0c24eafd91c6af26b')throw Error('native digest');
console.log(JSON.stringify(verify(JSON.parse(zlib.gunzipSync(raw).toString('utf8'))),null,2));
