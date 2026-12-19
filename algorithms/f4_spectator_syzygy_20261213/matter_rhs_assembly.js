// Native F4 matter RHS pullback: full flavour and signed ghost assembly.
function verify(data,oldInputs=null){
 const N=52,assert=(b,m)=>{if(!b)throw Error(m)},br=Array.from({length:N},()=>Array.from({length:N},()=>[])),D=Array.from({length:N},()=>Array(N).fill(0n)),B=Array.from({length:N},()=>Array(N).fill(0n));
 for(const [a,b,row] of data.brackets){br[a][b]=row.map(([t,v])=>[t,BigInt(v)]);br[b][a]=row.map(([t,v])=>[t,-BigInt(v)])}
 for(const [i,j,v] of data.metric)B[i][j]=BigInt(v);
 for(const [i,j,v] of data.inverse){let [a,b="1"]=String(v).split("/");assert(2n*BigInt(a)%BigInt(b)===0n,"metric denominator");D[i][j]=2n*BigInt(a)/BigInt(b)}
 const dp=[];for(let i=0;i<N;i++)for(let j=0;j<N;j++){let s=0n;for(let k=0;k<N;k++)s+=D[i][k]*B[k][j];assert(s===(i===j?2n:0n),"metric inverse");if(D[i][j])dp.push([i,j,D[i][j]])}
 const add=(m,k,v)=>{if(v){let s=(m.get(k)||0n)+v;if(s)m.set(k,s);else m.delete(k)}},eq=(a,b)=>a.size===b.size&&[...a].every(([k,v])=>b.get(k)===v);
 const fw=Array.from({length:N*N},()=>new Map),rv=Array.from({length:N*N},()=>new Map);
 // Two times the native symmetric colour fan in the ordered U,V output convention.
 for(let a=0;a<N;a++)for(let c=0;c<N;c++)for(const [i,j,d] of dp)for(const [u,x] of br[i][a])for(const [v,y] of br[j][c]){
  add(fw[a*N+c],u*N+v,d*x*y);add(fw[a*N+c],v*N+u,d*x*y);
 }
 // Independent inverse-metric contraction in the *output* ordering; no forward fan reused.
 const lb=Array.from({length:N},()=>Array.from({length:N},()=>new Map));
 for(let i=0;i<N;i++)for(let a=0;a<N;a++)for(const [u,x] of br[i][a])lb[u][i].set(a,x);
 for(let u=0;u<N;u++)for(let v=0;v<N;v++)for(const [i,j,d] of dp){
  for(const [a,x] of lb[u][i])for(const [c,y] of lb[v][j])add(rv[u*N+v],a*N+c,d*x*y);
  for(const [a,x] of lb[v][i])for(const [c,y] of lb[u][j])add(rv[u*N+v],a*N+c,d*x*y);
 }
 let nnz=0;for(let ac=0;ac<N*N;ac++){nnz+=fw[ac].size;for(const [uv,x] of fw[ac])assert(rv[uv].get(ac)===x,"complete forward/reverse fan");}
 assert(nnz===rv.reduce((s,m)=>s+m.size,0),"reverse support");
 const sign=w=>{let s=1n;for(let i=0;i<w.length;i++)for(let j=i+1;j<w.length;j++){if(w[i]===w[j])return 0n;if(w[i]>w[j])s=-s}return s};
 const sort=w=>[...w].sort((a,b)=>a-b);
 const perms=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
 const scalarKey=l=>l.map(([f,a])=>f*N+a).sort((a,b)=>a-b).join(",");
 const gkey=(u,v)=>sort(u).join(",")+"|"+sort(v).join(",");
 const key=(x,y,u,v)=>sort(x).join(",")+"|"+sort(y).join(",")+"|"+gkey(u,v);
 const rkey=(a,b,x,y,u,v)=>a+","+b+"|"+key(x,y,u,v);
 const parse=s=>s.split("|").map(w=>w.split(",").map(Number));
 function determinant(x,y){let out=new Map;for(const p of perms)for(const q of perms){let s=sign(p)*sign(q);add(out,scalarKey([...x.map((a,i)=>[p[i],a]),...y.map((a,i)=>[q[i],a])]),s)}return out}
 function ghostTerms(a,c,u,v){
  let r=[];for(const [uv,f] of fw[a*N+c]){let U=[Math.floor(uv/N),...u],V=[uv%N,...v],s=sign(U)*sign(V);if(s)r.push([gkey(U,V),f*s])}return r;
 }
 // Forward functional-coordinate row, one same-column term and six spectator terms.
 function row(a,b,x,y,u,v){
  let r=new Map;function put(c,X,Y,m){let s=sign(X)*sign(Y);if(!s)return;for(const [uv,f] of ghostTerms(a,c,u,v))add(r,sort(X).join(",")+"|"+sort(Y).join(",")+"|"+uv,m*s*f)}
  put(b,x,y,3n);
  for(let k=0;k<3;k++){let X=[...x],Y=[...y];X[k]=b;Y[k]=b;put(x[k],X,y,1n);put(y[k],x,Y,1n)}
  return r;
 }
 // Transpose application to a sparse old functional: ordered cubes, sorted exterior words.
 // No coordinate restriction is made; input entries may be any rational coefficient vector
 // after a common denominator has been cleared.
 function assemble(old){
  let out=new Map;
  for(const [k,h] of old){let [x,y,U,V]=parse(k);assert(x.length===3&&y.length===3&&U.length===5&&V.length===5,"old word shape");
   for(let i=0;i<5;i++)for(let j=0;j<5;j++){
    let u=U.filter((_,t)=>t!==i),v=V.filter((_,t)=>t!==j),s=(i+j)%2?-h:h;
    for(const [ac,f] of rv[U[i]*N+V[j]]){
     let a=Math.floor(ac/N),c=ac%N;
     add(out,rkey(a,c,x,y,u,v),3n*s*f);
     for(let t=0;t<3;t++){
      let X=[...x],Y=[...y];X[t]=c;Y[t]=c;
      let sx=sign(X),sy=sign(Y);
      if(sx)add(out,rkey(a,x[t],X,y,u,v),sx*s*f);
      if(sy)add(out,rkey(a,y[t],x,Y,u,v),sy*s*f);
     }
    }
   }
  }return out;
 }
 if(oldInputs!==null){
  return oldInputs.map(old=>{
   assert(old instanceof Map,"expected Map of integer old functional evaluations");
   for(const [k,v] of old){
    const words=parse(k);
    assert(words.length===4&&words.map(w=>w.length).join(",")==="3,3,5,5","old input shape");
    assert(words.every(w=>w.every(t=>Number.isInteger(t)&&t>=0&&t<N)&&w.every((t,i)=>i===0||w[i-1]<t)),"old input ordering");
    assert(typeof v==="bigint","old coefficient must be exact BigInt");
   }
   return assemble(old);
  });
 }
 // Independent literal flavour expansion: all 3*6*6 assignments, all seven active scalar slots.
 // For each surviving complement remove exactly that scalar, never remove a spectator ghost.
 function direct(a,b,x,y,u,v){
  let r=new Map;for(let I=0;I<3;I++)for(const p of perms)for(const q of perms){
   let z=[[I,b],...x.map((c,i)=>[p[i],c]),...y.map((c,i)=>[q[i],c])],s=sign(p)*sign(q);
   for(let t=0;t<7;t++)if(z[t][0]===I){let S=scalarKey(z.filter((_,j)=>j!==t));for(const [uv,f] of ghostTerms(a,z[t][1],u,v))add(r,S+"|"+uv,s*f)}
  }return r;
 }
 function expandRow(r){let z=new Map;for(const [k,f] of r){let [x,y,U,V]=parse(k);let uv=gkey(U,V);for(const [s,w] of determinant(x,y))add(z,s+"|"+uv,f*w)}return z;}
 // The formal flavour test with distinct labels and then all 7^2 collision patterns is exact.
 // For every (b, spectator slot) identification, compare the full scalar polynomial.
 let flavorChecks=0;for(let i=0;i<7;i++)for(let j=0;j<7;j++){
  let C=[0,1,2,3,4,5,6];C[i]=C[j];let [b,...s]=C,x=s.slice(0,3),y=s.slice(3);
  let raw=Array.from({length:7},()=>new Map),fac=Array.from({length:7},()=>new Map);
  for(let I=0;I<3;I++)for(const p of perms)for(const q of perms){
   let z=[[I,b],...x.map((c,i)=>[p[i],c]),...y.map((c,i)=>[q[i],c])];
   for(let t=0;t<7;t++)if(z[t][0]===I)add(raw[t],scalarKey(z.filter((_,k)=>k!==t)),sign(p)*sign(q));
  }
  for(const [k,v] of determinant(x,y))add(fac[0],k,3n*v);
  for(let t=0;t<3;t++){let X=[...x],Y=[...y];X[t]=b;Y[t]=b;for(const [k,v] of determinant(X,y))add(fac[t+1],k,v);for(const [k,v] of determinant(x,Y))add(fac[t+4],k,v);}
  for(let t=0;t<7;t++){assert(eq(raw[t],fac[t]),"literal flavour coefficient");flavorChecks++}
 }
 // Full native polynomial test on specified colour words, including collisions, ghost signs,
 // nonzero spectator terms and a complete exact reverse application.
 const cases=[
 [0,4,[4,7,8],[0,4,9],[11,12,18,42],[9,11,17,42]],
 [4,7,[0,4,8],[1,5,9],[0,1,2,3],[4,5,6,7]],
 [9,10,[2,11,17],[3,12,18],[1,4,7,20],[2,5,8,21]],
 [27,51,[0,24,27],[1,10,51],[11,12,18,42],[9,11,17,42]],
 [4,4,[0,4,4],[1,5,9],[0,1,2,3],[4,5,6,7]],
 [24,10,[7,13,22],[8,14,23],[3,16,29,42],[4,17,30,43]],
 [0,0,[4,7,8],[0,4,9],[11,12,18,42],[9,11,17,42]],
 [51,27,[10,24,27],[0,1,51],[2,4,6,8],[1,3,5,7]]
 ];
 let control=[];for(const C of cases){let a=direct(...C),b=expandRow(row(...C));assert(eq(a,b),"native full polynomial");control.push({input:C,ordered_cube_terms:row(...C).size,literal_monomials:a.size});}
 // Three signed sparse controls; every nonzero transpose output and independent support
 // obtained from all 25 ghost deletions and reverse fan columns is checked against forward rows.
 const old=new Map;add(old,key([0,4,7],[1,5,8],[0,9,11,12,42],[1,10,17,18,42]),3n);
 add(old,key([0,4,8],[1,5,9],[0,9,11,12,42],[1,10,17,18,42]),-5n);
 add(old,key([1,10,24],[4,27,51],[2,4,6,8,10],[1,3,5,7,9]),7n);
 let out=assemble(old),checked=0;
 // Independently enumerate all potential source labels, ignoring signs and cancellations.
 let support=new Set;
 for(const [k] of old){let [x,y,U,V]=parse(k);for(let i=0;i<5;i++)for(let j=0;j<5;j++){
  let u=U.filter((_,t)=>t!==i),v=V.filter((_,t)=>t!==j);
  for(let a=0;a<N;a++)for(let c=0;c<N;c++)if(fw[a*N+c].has(U[i]*N+V[j])){
    support.add(rkey(a,c,x,y,u,v));
    for(let t=0;t<3;t++){let X=[...x],Y=[...y];X[t]=c;Y[t]=c;if(sign(X))support.add(rkey(a,x[t],X,y,u,v));if(sign(Y))support.add(rkey(a,y[t],x,Y,u,v));}
  }
 }}
 for(const k of support){let [[a,b],x,y,u,v]=parse(k),s=0n;for(const [l,f] of row(a,b,x,y,u,v))s+=f*(old.get(l)||0n);assert(s===(out.get(k)||0n),"transpose application");checked++}
 assert([...out.keys()].every(k=>support.has(k)),"transpose output support");
 let sum=0n;for(const v of out.values())sum+=v*v;
 return {native_colours:N,logical_fan_coefficients:N**4,nonzero_symmetrized_fan_coefficients:nnz,complete_flavour_slot_checks:flavorChecks,native_literal_controls:control,old_sparse_control_words:old.size,complete_reverse_candidate_rows:support.size,reverse_rows_checked:checked,nonzero_reverse_rows:out.size,reverse_coefficient_squared_sum:sum.toString(),score_change:0};
}
const fs=require('node:fs'),zlib=require('node:zlib'),crypto=require('node:crypto'),path=require('node:path');
const raw=Buffer.from(fs.readFileSync(path.join(__dirname,'../f4_seventh_extension_20261212/native.b64'),'utf8'),'base64');
if(crypto.createHash('sha256').update(raw).digest('hex')!=='2246b69a5339fbeccecbdbe9551dbe863b161ac347077cf0c24eafd91c6af26b')throw Error('native digest');
const native=JSON.parse(zlib.gunzipSync(raw).toString('utf8'));
module.exports={assembleOldColumns:columns=>verify(native,columns)};
if(require.main===module){
 if(process.argv.length===2)console.log(JSON.stringify(verify(native),null,2));
 else if(process.argv.length===4&&process.argv[2]==='--old'){
  const input=JSON.parse(fs.readFileSync(process.argv[3],'utf8'));
  const columns=input.map(rows=>{
   const m=new Map;
   for(const [k,v] of rows){if(typeof v!=='string'||!/^-?[0-9]+$/.test(v)||m.has(k))throw Error('invalid old coefficient');m.set(k,BigInt(v));}
   return m;
  });
  console.log(JSON.stringify(verify(native,columns).map(m=>[...m].sort((a,b)=>a[0]<b[0]?-1:a[0]>b[0]?1:0).map(([k,v])=>[k,v.toString()]))));
 }else throw Error('usage: node matter_rhs_assembly.js [--old old-columns.json]');
}
