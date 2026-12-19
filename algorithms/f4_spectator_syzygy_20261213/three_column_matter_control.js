// Complete three-factor local matter compatibility controls; actual native F4, no cochain selection.
const fs=require('node:fs'),zlib=require('node:zlib'),crypto=require('node:crypto'),path=require('node:path');
function control(data){
 const N=52,P=6096384n,assert=(x,s)=>{if(!x)throw Error(s)},add=(m,k,v)=>{if(v){let z=(m.get(k)||0n)+v;if(z)m.set(k,z);else m.delete(k)}},acc=(m,r,c)=>{for(const [k,v] of r)add(m,k,v*c)},equal=(a,b)=>a.size===b.size&&[...a].every(([k,v])=>b.get(k)===v);
 const B=Array.from({length:N},()=>[]),D=Array.from({length:N},()=>[]),br=Array.from({length:N},()=>Array.from({length:N},()=>[]));
 for(const [i,j,v] of data.metric)B[i].push([j,BigInt(v)]);
 for(const [i,j,v] of data.inverse){let [a,b="1"]=String(v).split("/");assert(2n*BigInt(a)%BigInt(b)===0n,"metric denom");D[i].push([j,2n*BigInt(a)/BigInt(b)]);}
 for(const [a,b,row] of data.brackets){br[a][b]=row.map(([i,v])=>[i,BigInt(v)]);br[b][a]=row.map(([i,v])=>[i,-BigInt(v)]);}
 const pair=(a,b)=>a*N+b,word=(a,b,c)=>(a*N+b)*N+c,unword=w=>[Math.floor(w/N/N),Math.floor(w/N)%N,w%N],wedge=(a,b,c)=>{if(a===b||a===c||b===c)return null;let s=(Number(a>b)+Number(a>c)+Number(b>c))%2?-1n:1n;return [word(...[a,b,c].sort((x,y)=>x-y)),s];};
 const delta=Array.from({length:N},()=>new Map);
 for(let a=0;a<N;a++)for(let b=a+1;b<N;b++)for(const [t,v] of br[a][b])for(const [m,g] of B[t])for(const [i,x] of D[a])for(const [j,y] of D[b])if(i!==j)add(delta[m],pair(Math.min(i,j),Math.max(i,j)),v*g*x*y*(i<j?1n:-1n));
 function Kcol(w){const [a,b,c]=unword(w),z=new Map;for(const [i,v] of br[a][b])add(z,pair(i,c),v);for(const [i,v] of br[a][c])add(z,pair(i,b),-v);for(const [i,v] of br[b][c])add(z,pair(i,a),v);return z;}
 function Jcol(p){return br[Math.floor(p/N)][p%N];}
 function KTcol(p){let a=Math.floor(p/N),b=p%N,z=new Map;for(const [q,v] of delta[a]){let w=wedge(Math.floor(q/N),q%N,b);if(w)add(z,w[0],v*w[1]);}return z;}
 function apply(f,r){let z=new Map;for(const [p,v] of r)acc(z,f(p),v);return z;}
 function inverseNumerator(r){assert(apply(Jcol,r).size===0,"local compatibility");let x1=apply(Kcol,apply(KTcol,r)),x2=apply(Kcol,apply(KTcol,x1)),x3=apply(Kcol,apply(KTcol,x2)),q=new Map(x3);acc(q,x2,228n);acc(q,x1,17552n);acc(q,r,552384n);let h=new Map;acc(h,apply(KTcol,q),-1n);let want=new Map;acc(want,r,P);assert(equal(apply(Kcol,h),want),"right inverse");return h;}
 const key=(a,b,c)=>`${a},${b},${c}`,parts=s=>s.split(",").map(Number);
 function outer(m,a,b,c,s){for(const [i,x] of a)for(const [j,y] of b)for(const [k,z] of c)add(m,key(i,j,k),s*x*y*z);}
 function contract(t,i,f){let z=new Map;for(const [k,v] of t){const a=parts(k);for(const [p,w] of f(a[i])){let q=a.slice();q[i]=p;add(z,key(...q),v*w);}}return z;}
 function transfer13(t){let z=new Map;for(const [k,v] of t){let [a,b,c]=parts(k).map(unword);for(let j=0;j<3;j++){let x=c[j];if(a.includes(x))continue;let i=a.filter(y=>y<x).length,aa=[...a,x].sort((p,q)=>p-q),cc=c.filter((_,h)=>h!==j);add(z,aa.join(".")+"/"+b.join(".")+"/"+cc.join("."),v*((6+j+i)%2?-1n:1n));}}return z;}
 // Direct construction from the three pair-valued right-hand sides and
 // their common double/triple contractions, expressed as rank-one factors.
 // The supplied v is used only to manufacture a known compatible control.
 function rhsControl(v){let r=apply(Kcol,v),l=inverseNumerator(r),h=new Map,known=new Map,rs=[new Map,new Map,new Map];
 outer(known,v,v,v,1n);assert(transfer13(known).size===0,"known control not straightened");
 outer(rs[0],r,v,v,1n);outer(rs[1],v,r,v,1n);outer(rs[2],v,v,r,1n);
 for(let i=0;i<3;i++){assert(equal(contract(known,i,Kcol),rs[i]),"literal RHS");assert(contract(rs[i],i,Jcol).size===0,"J_i R_i");}
 for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)assert(equal(contract(rs[i],j,Kcol),contract(rs[j],i,Kcol)),"mixed compatibility");
 // Common denominator P^3; singleton, double, triple RHS inverses.
 outer(h,l,v,v,P*P);outer(h,v,l,v,P*P);outer(h,v,v,l,P*P);
 outer(h,l,l,v,-P);outer(h,l,v,l,-P);outer(h,v,l,l,-P);outer(h,l,l,l,1n);
 for(let i=0;i<3;i++){let want=new Map;acc(want,rs[i],P*P*P);assert(equal(contract(h,i,Kcol),want),"simultaneous full residual");}
 const tr=transfer13(h),witness=tr.entries().next().value;
 return {cube:[...v].map(([w,x])=>[unword(w),x.toString()]),local_rhs_terms:r.size,local_inverse_terms:l.size,complete_rhs_terms:rs.map(x=>x.size),solution_numerator_terms:h.size,transfer_residual_terms:tr.size,first_transfer_residual:witness?[witness[0],witness[1].toString()]:null,denominator:(P*P*P).toString()};
 }
 // Deterministic native controls; at most 120 trials, each one is a
 // full original tensor identity, not a minor or a selected output.
 let controls=[],trials=0;
 for(let a=0;a<8&&controls.length<2;a++)for(let b=a+1;b<12&&controls.length<2;b++)for(let c=b+1;c<16&&controls.length<2;c++){
   let v=new Map([[word(a,b,c),1n]]),r=apply(Kcol,v);if(!r.size)continue;let l=inverseNumerator(r);if(l.size>45)continue;trials++;let t=rhsControl(v);if(t.transfer_residual_terms)controls.push(t);if(trials>=120)break;
 }
 assert(controls.length===2,"need two literal transfer obstructions");
 // A genuinely multi-word decomposable cube, sharing the first two
 // colours; no new rank is inferred from these control tensors.
 const [a,b,c]=controls[0].cube[0][0],d=Array.from({length:N},(_,i)=>i).find(i=>i>c&&i!==a&&i!==b);
 const v=new Map([[word(a,b,c),1n],[word(a,b,d),2n]]),mixed=rhsControl(v);
 return {status:"passed",native_colours:N,denominator:P.toString(),trials,controls,mixed,score_change:0};
}
const raw=Buffer.from(fs.readFileSync(path.join(__dirname,'../f4_seventh_extension_20261212/native.b64'),'utf8'),'base64');if(crypto.createHash('sha256').update(raw).digest('hex')!=='2246b69a5339fbeccecbdbe9551dbe863b161ac347077cf0c24eafd91c6af26b')throw Error('native digest');console.log(JSON.stringify(control(JSON.parse(zlib.gunzipSync(raw).toString('utf8'))),null,2));
