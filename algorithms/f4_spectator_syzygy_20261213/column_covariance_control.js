// Exact native complete-column matter covariance and normal-equation checks.
const fs=require('node:fs'),zlib=require('node:zlib'),crypto=require('node:crypto'),path=require('node:path');
function verify(data){
 const N=52, M=3*N, assert=(x,s)=>{if(!x)throw Error(s)}, br=Array.from({length:N},()=>Array.from({length:N},()=>[])),rev=Array.from({length:N},()=>[]);
 for(const [a,b,row] of data.brackets){br[a][b]=row.map(([t,v])=>[t,BigInt(v)]);br[b][a]=row.map(([t,v])=>[t,-BigInt(v)]);for(const [t,v] of row){rev[t].push([a,b,BigInt(v)]);rev[t].push([b,a,-BigInt(v)]);}}
 const add=(m,k,v)=>{if(v){let z=(m.get(k)||0n)+v;if(z)m.set(k,z);else m.delete(k)}},acc=(m,r,c=1n)=>{for(const [k,v] of r)add(m,k,c*v)},same=(a,b)=>a.size===b.size&&[...a].every(([k,v])=>b.get(k)===v),sg=n=>n%2?-1n:1n;
 const key=(w,t=-1)=>t+"|"+w.join(","),parse=s=>{let [t,w]=s.split("|");return [+t,w? w.split(",").map(Number):[]]},spec=a=>Math.floor(a/N);
 const pairs=[];for(let i=0;i<3;i++)for(let j=i;j<3;j++)pairs.push([i,j]);
 const transfers=[];for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(i!==j)transfers.push([i,j]);
 function insert(w,x){if(w.includes(x))return null;let k=w.filter(y=>y<x).length;return [[...w.slice(0,k),x,...w.slice(k)],sg(k)];}
 function transfer(m,p,q){let z=new Map;for(const [k,v] of m){let [t,w]=parse(k);for(let j=0;j<w.length;j++)if(spec(w[j])===q){let a=p*N+w[j]%N,r=insert(w.filter((_,i)=>i!==j),a);if(r)add(z,key(r[0],t),v*sg(j)*r[1]);}}return z;}
 // Ordered annihilator definition: B_ii counts the two orderings.
 function bracket(m,i,j){let z=new Map;for(const [k,v] of m){let [t,w]=parse(k);assert(t===-1,"unexpected mark");for(let a=0;a<w.length;a++)if(spec(w[a])===i)for(let b=0;b<w.length;b++)if(a!==b&&spec(w[b])===j){const sign=sg(a+b-Number(b>a)),rest=w.filter((_,c)=>c!==a&&c!==b);for(const [r,f] of br[w[a]%N][w[b]%N])add(z,key(rest,r),v*sign*f);}}return z;}
 // Independent direct unordered-pair removal and literal transpose insertion.
 function bracketUnordered(m,i,j){let z=new Map;for(const [k,v] of m){let [t,w]=parse(k);assert(t===-1,"unexpected mark");for(let a=0;a<w.length;a++)for(let b=a+1;b<w.length;b++){if(spec(w[a])!==i||spec(w[b])!==j)continue;for(const [r,f] of br[w[a]%N][w[b]%N])add(z,key(w.filter((_,c)=>c!==a&&c!==b),r),v*f*sg(a+b-1)*(i===j?2n:1n));}}return z;}
 function transpose(m,i,j){let z=new Map;for(const [k,v] of m){let [t,w]=parse(k);assert(t>=0,"missing mark");for(const [a,b,f] of rev[t]){let u=i*N+a,r=j*N+b;if(u===r||i===j&&u>r)continue;let first=insert(w,r);if(!first)continue;let second=insert(first[0],u);if(!second)continue;add(z,key(second[0]),v*f*first[1]*second[1]*(i===j?2n:1n));}}return z;}
 function normal(rhs){let z=new Map;for(let k=0;k<pairs.length;k++){const [i,j]=pairs[k];acc(z,transpose(rhs[k],i,j),i===j?1n:2n);}return z;}
 const pidx=(i,j)=>pairs.findIndex(([a,b])=>a===Math.min(i,j)&&b===Math.max(i,j));
 let pairWords=0,commutators=0,transposeChecks=0;
 // On degree two the commutator is itself a two-annihilator operator;
 // every coefficient is tested, so the result holds on all degrees.
 for(let a=0;a<M;a++)for(let b=a+1;b<M;b++){
  const w=new Map([[key([a,b]),1n]]),B=pairs.map(([i,j])=>bracket(w,i,j));pairWords++;
  for(let k=0;k<pairs.length;k++){const [i,j]=pairs[k];assert(same(B[k],bracketUnordered(w,i,j)),"independent bracket signs");}
  for(const [p,q] of transfers){let tw=transfer(w,p,q);for(let k=0;k<pairs.length;k++){const [i,j]=pairs[k],lhs=bracket(tw,i,j),want=new Map; // T B=0 on degree zero
   if(p===i)acc(want,B[pidx(q,j)]);if(p===j)acc(want,B[pidx(i,q)]);assert(same(lhs,want),"two-annihilator covariance");commutators++;}}
 }
 // Complete pair transpose equality against all literal ordered input entries.
 for(let k=0;k<pairs.length;k++){let [i,j]=pairs[k];for(let t=0;t<N;t++){let w=new Map([[key([],t),1n]]),a=transpose(w,i,j),want=new Map;for(let u=0;u<M;u++)for(let v=u+1;v<M;v++){if(spec(u)!==i||spec(v)!==j)continue;for(const [r,f] of br[u%N][v%N])if(r===t)add(want,key([u,v]),f*(i===j?2n:1n));}assert(same(a,want),"complete transpose");transposeChecks++;}}
 const controls=[];
 for(const cubes of [[[[0,4,7],1n]],[[[0,4,8],1n]],[[[0,4,7],1n],[[0,4,8],2n]]]){
  let h=new Map;for(const [a,x] of cubes)for(const [b,y] of cubes)for(const [c,z] of cubes)add(h,key([...a,...b.map(v=>v+N),...c.map(v=>v+2*N)]),x*y*z);
  for(const [p,q] of transfers)assert(!transfer(h,p,q).size,"control not straightened");
  const rhs=pairs.map(([i,j])=>bracket(h,i,j)),derived=rhs.map((r,k)=>{const [i,j]=pairs[k];if(i===j)return r;let z=transfer(rhs[pidx(i,i)],i,j);let out=new Map;for(const [s,v] of z){assert(v%2n===0n,"half");add(out,s,-v/2n);}return out;});
  for(let k=0;k<6;k++){const [i,j]=pairs[k];assert(same(rhs[k],derived[k]),"mixed RHS");assert(same(rhs[k],bracketUnordered(h,i,j)),"full literal sign");}
  let checks=0;for(const [p,q] of transfers)for(let k=0;k<6;k++){const [i,j]=pairs[k],lhs=transfer(rhs[k],p,q),want=new Map;if(p===i)acc(want,rhs[pidx(q,j)],-1n);if(p===j)acc(want,rhs[pidx(i,q)],-1n);assert(same(lhs,want),"full seven-letter covariance");checks++;}
  const f=normal(derived);for(const [p,q] of transfers)assert(transfer(f,p,q).size===0,"normal RHS not straightened");
  let lhs=0n,rhsNorm=0n;for(const [s,v] of h)lhs+=v*(f.get(s)||0n);for(let k=0;k<6;k++){let [i,j]=pairs[k];for(const v of rhs[k].values())rhsNorm+=v*v*(i===j?1n:2n);}assert(lhs===rhsNorm,"normal form energy");
  controls.push({cube:cubes.map(([w,v])=>[w,v.toString()]),source_terms:h.size,rhs_terms:rhs.map(x=>x.size),covariance_checks:checks,normal_rhs_terms:f.size,all_six_normal_transfers_zero:true,normal_energy:lhs.toString()});
 }
 return {native_colours:N,degree_two_words:pairWords,commutator_checks:commutators,complete_transpose_checks:transposeChecks,controls,score_change:0};
}
const raw=Buffer.from(fs.readFileSync(path.join(__dirname,'../f4_seventh_extension_20261212/native.b64'),'utf8'),'base64');if(crypto.createHash('sha256').update(raw).digest('hex')!=='2246b69a5339fbeccecbdbe9551dbe863b161ac347077cf0c24eafd91c6af26b')throw Error('native digest');console.log(JSON.stringify(verify(JSON.parse(zlib.gunzipSync(raw).toString('utf8'))),null,2));
