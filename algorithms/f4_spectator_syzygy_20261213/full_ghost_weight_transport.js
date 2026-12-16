// Exact full highest-tensor reconstruction from each complete A4 seed.
// No cochain is projected or selected. The complete original pair basis
// is counted and every nonzero native coefficient is checked in all rows.
function transportGhost(data,cert,labels,includeTensors=false){
 const assert=(v,s)=>{if(!v)throw Error(s)},N=52,base=N**4;
 const B=Array.from({length:N},()=>Array(N).fill(0n)),D=Array.from({length:N},()=>Array(N).fill(0)),br=Array.from({length:N},()=>Array.from({length:N},()=>[]));
 const gcd=(a,b)=>{if(a<0n)a=-a;if(b<0n)b=-b;while(b){let t=a%b;a=b;b=t;}return a;};
 const Q=(a,b=1n)=>{assert(b!==0n,"denominator");if(!a)return [0n,1n];let g=gcd(a,b);return b<0n?[-a/g,-b/g]:[a/g,b/g];};
 const qa=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),qm=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),qd=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),qi=x=>[BigInt(x),1n],qz=qi(0),qs=a=>a[1]===1n?String(a[0]):a[0]+"/"+a[1],qp=x=>{let [a,b="1"]=String(x).split("/");return Q(BigInt(a),BigInt(b));};
 const addq=(z,k,v)=>{if(!v[0])return;let x=qa(z.get(k)||qz,v);if(x[0])z.set(k,x);else z.delete(k);};
 const addi=(z,k,v)=>{if(!v)return;let x=(z.get(k)||0n)+v;if(x)z.set(k,x);else z.delete(k);};
 for(const [i,j,v] of data.metric)B[i][j]=BigInt(v);
 for(const [i,j,v] of data.inverse){let a=qm(qp(v),qi(2));assert(a[1]===1n,"native doubled inverse");D[i][j]=Number(a[0]);}
 for(const [i,j,row] of data.brackets){br[i][j]=row.map(([k,v])=>[k,v]);br[j][i]=row.map(([k,v])=>[k,-v]);}
 const w=Array.from({length:N},(_,i)=>Array.from({length:4},(_,h)=>br[h][i].find(x=>x[0]===i)?.[1]||0));
 const zero=[0,0,0,0],add=(a,b)=>a.map((x,i)=>x+b[i]),sub=(a,b)=>a.map((x,i)=>x-b[i]),key=a=>a.join(","),eq=(a,b)=>key(a)===key(b),cmp=(a,b)=>{for(let i=0;i<4;i++)if(a[i]!==b[i])return a[i]-b[i];return 0;};
 const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
 const coords=v=>data.raising.map((e,i)=>{let h=Array(4).fill(0);for(const [k,x] of br[e][data.lowering[i]])h[k]=x;let n=2*dot(h,v),d=dot(h,w[e]);assert(n%d===0,"Dynkin coordinate");return n/d;});
 const pos=Array.from({length:N-4},(_,i)=>i+4).filter(i=>cmp(w[i],zero)>0);
 assert(pos.length===24&&eq(coords(pos.reduce((s,i)=>add(s,w[i]),zero)),[2,2,2,2]),"positive root convention");
 const rho2=pos.reduce((s,i)=>add(s,w[i]),zero),roots=pos.map(e=>{let f=w.findIndex(v=>eq(v,w[e].map(x=>-x)));assert(f>=4&&D[e][f]!==0,"opposite root");return [e,f,D[e][f]];});
 const c2=v=>{let t=0;for(let i=0;i<4;i++)for(let j=0;j<4;j++)t+=D[i][j]*v[i]*(v[j]+rho2[j]);assert(t%2===0,"integral Casimir");return t/2;};
 const sign=a=>{let s=1;for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++){if(a[i]===a[j])return [[],0];if(a[i]>a[j])s=-s;}return [a.slice().sort((x,y)=>x-y),s];};
 const enc=a=>a.reduce((n,x)=>n*N+x,0),dec=(n,k)=>{let a=[];for(let i=0;i<k;i++){a.unshift(n%N);n=Math.floor(n/N);}assert(!n,"word code");return a;};
 const pkey=(u,v)=>u*base+v,split=p=>[Math.floor(p/base),p%base],wt=a=>a.reduce((s,i)=>add(s,w[i]),zero);
 const maskword=m=>{let a=[];m=BigInt(m);for(let i=0;i<N;i++)if((m>>BigInt(i))&1n)a.push(i);assert(a.length===4,"seed word");return a;};
 const theta=data.longest_weyl.map(([i,s])=>[i,-Number(s)]),mirror=a=>{let [b,s]=sign(a.map(i=>theta[i][0]));for(let i of a)s*=theta[i][1];return [b,s];};
 const low=[11,12,18,42],high=mirror(low)[0],alpha=wt(high);
 assert(eq(coords(alpha),[0,0,2,1])&&c2(alpha)===72,"A4 highest convention");
 function wedgeMetric(a,b){if(!a.length)return 1n;let x=0n;for(let j=0;j<b.length;j++)if(B[a[0]][b[j]])x+=(j%2?-1n:1n)*B[a[0]][b[j]]*wedgeMetric(a.slice(1),b.filter((_,i)=>i!==j));return x;}
 const norm=wedgeMetric(low,high);assert(norm!==0n,"highest line norm");
 // Enumerate the full native pair weight space; never infer its size from support.
 const groups=new Map,wordWeights=new Map;
 for(let a=0;a<N;a++)for(let b=a+1;b<N;b++)for(let c=b+1;c<N;c++)for(let d=c+1;d<N;d++){
   let u=[a,b,c,d],v=wt(u),k=key(v);groups.set(k,(groups.get(k)||0)+1);wordWeights.set(enc(u),v);
 }
 assert(wordWeights.size===270725,"complete exterior basis");
 const acache=new Map;
 function action(u,e){
   let k=u*N+e;if(acache.has(k))return acache.get(k);
   let a=dec(u,4),z=new Map;
   for(let i=0;i<4;i++)for(const [b,v] of br[e][a[i]]){let q=a.slice();q[i]=b;let [x,s]=sign(q);if(s){let y=enc(x),r=(z.get(y)||0)+s*v;if(r)z.set(y,r);else z.delete(y);}}
   let out=[...z];acache.set(k,out);return out;
 }
 const partners=B.map(row=>row.map((x,i)=>[i,x]).filter(([,x])=>x)),dualCache=new Map;
 function dual(u){
   if(dualCache.has(u))return dualCache.get(u);
   let a=dec(u,4),z=new Map;
   function visit(i,b,x){if(i===4){let [v,s]=sign(b);if(s)addi(z,enc(v),x*BigInt(s));return;}for(const [j,y] of partners[a[i]])visit(i+1,[...b,j],x*y);}
   visit(0,[],1n);let out=[...z];dualCache.set(u,out);return out;
 }
 function integerTensor(T){let den=1n;for(let x of T.values())den=den/gcd(den,x[1])*x[1];let Z=new Map([...T].map(([p,x])=>[p,x[0]*(den/x[1])]));return [Z,den];}
 function verify(Z,den,record,j){
   let R=new Map,seed=new Map,checks=0;
   function push(k,x){checks++;addi(R,k,x);}
   for(const [p,x] of Z){let [U,V]=split(p),u=dec(U,4),v=dec(V,4);
     assert(eq(add(wt(u),wt(v)),labelWeight),"literal weight");
     assert(Z.get(pkey(V,U))===x,"exchange symmetry");
     for(const e of data.raising){
       for(const [a,s] of action(U,e))push("R,"+e+","+pkey(a,V),x*BigInt(s));
       for(const [a,s] of action(V,e))push("R,"+e+","+pkey(U,a),x*BigInt(s));
     }
     for(let side=0;side<2;side++){let a=side?v:u,b=side?U:V;
       for(let i=0;i<4;i++)for(let k=i+1;k<4;k++){let rem=enc(a.filter((_,h)=>h!==i&&h!==k)),s=(i+k-1)%2?-1:1;
         for(const [c,z] of br[a[i]][a[k]])push("P,"+side+","+c+","+rem+","+b,x*BigInt(s*z));}}
     for(let i=0;i<4;i++){let a=u[i],ur=enc(u.filter((_,h)=>h!==i));
       for(let k=0;k<4;k++){let vr=enc(v.filter((_,h)=>h!==k)),s=(i+k)%2?-1:1;
         for(const [c,z] of br[a][v[k]])push("M,"+c+","+ur+","+vr,x*BigInt(s*z));}
       let [b,s]=sign([a,...v]);if(s)push("S,"+ur+","+enc(b),x*BigInt(s*(i%2?-1:1)));
     }
     let a=wedgeMetric(low,u);if(a)addi(seed,V,x*a);
   }
   assert(R.size===0,"full literal rows "+record.weight+" "+j+" residuals "+R.size);
   const expected=new Map(Object.entries(record.seed_rows).map(([m,v])=>[enc(maskword(m)),qp(v[j])]).filter(([,x])=>x[0]));
   assert(seed.size===expected.size&&[...seed].every(([v,x])=>qs(Q(x,den))===qs(expected.get(v)||qz)),"complete seed equality");
   return checks;
 }
 let labelWeight;
 const result=[];
 for(const label of labels){
   const record=cert.records.find(r=>key(r.weight)===label.split("").join(","));
   assert(record&&record.kernel_dim>0,"active label");
   let k=record.kernel_dim,seedwords=Object.keys(record.seed_rows).map(maskword);
   labelWeight=add(alpha,wt(seedwords[0]));
   assert(eq(coords(labelWeight),record.weight)&&seedwords.every(u=>eq(add(alpha,wt(u)),labelWeight)),"highest weight");
   let layers=[...groups.keys()].map(s=>s.split(",").map(Number)).filter(v=>groups.has(key(sub(labelWeight,v)))).sort((a,b)=>-cmp(a,b));
   let pairCount=layers.reduce((s,v)=>s+groups.get(key(v))*groups.get(key(sub(labelWeight,v))),0);
   const tensors=[],metrics=[],termCounts=[],rowChecks=[],transportCounts=[],normDens=[];
   for(let j=0;j<k;j++){
     let acc=new Map,T=new Map,top=new Map;
     for(const [m,row] of Object.entries(record.seed_rows)){let x=qp(row[j]);if(x[0])top.set(pkey(enc(high),enc(maskword(m))),qd(x,qi(norm)));}
     assert(top.size>0,"seed column");
     let updates=0,used=0;
     for(const mu of layers){
       let K=key(mu),U=acc.get(K);
       if(eq(mu,alpha)){assert(!U,"top has no incoming recurrence");U=top;}
       else if(U&&U.size){
         let d=72-c2(mu);assert(d>0,"nonzero outside A4 Casimir support: "+label+" "+K+" "+d);
         for(const [p,x] of U)U.set(p,qd(x,qi(d)));
       }
       if(!U||!U.size)continue;
       used++;acc.delete(K);
       for(const [p,x] of U){
         assert(!T.has(p),"duplicate pair");T.set(p,x);
         let [u,v]=split(p);
         assert(eq(wordWeights.get(u),mu),"first weight");
         for(const [e,f,c] of roots){
           let dest=key(sub(mu,w[e]));
           let L=action(u,f),M=action(v,e);
           if(!L.length||!M.length)continue;
           assert(groups.has(dest)&&groups.has(key(sub(labelWeight,sub(mu,w[e])))),"literal target space");
           let Z=acc.get(dest);if(!Z){Z=new Map;acc.set(dest,Z);}
           for(const [a,s] of L)for(const [b,t] of M){addq(Z,pkey(a,b),qm(x,qi(-c*s*t)));updates++;}
         }
       }
     }
     assert([...acc.values()].every(z=>!z.size),"unvisited weights");
     let [Z,den]=integerTensor(T);
     let checks=verify(Z,den,record,j);
     tensors.push([Z,den]);termCounts.push(Z.size);rowChecks.push(checks);transportCounts.push({nonzero_weight_layers:used,native_recurrence_updates:updates});normDens.push(String(den));
   }
   let gram=[],contractions=0;
   for(const [Z,d] of tensors){
     let C=new Map;
     for(const [p,x] of Z){let [U,V]=split(p),[u,s]=mirror(dec(U,4)),[v,t]=mirror(dec(V,4));
       for(const [a,b] of dual(enc(u)))for(const [c,e] of dual(enc(v))){addi(C,pkey(a,c),x*BigInt(s*t)*b*e);contractions++;}
     }
     gram.push(tensors.map(([Y,e])=>{let z=0n;for(const [p,x] of C)z+=x*(Y.get(p)||0n);return Q(z,d*e);}));
   }
   // A second contraction, independent of the sparse dual-row expansion:
   // match opposite multisets of individual weights and compute the
   // entire exterior determinant directly for each possible pair.
   const wkey=(u,neg)=>u.map(i=>key(w[i].map(x=>neg?-x:x))).sort().join(";");
   const groups2=tensors.map(([Z])=>{let G=new Map;for(const [p,x] of Z){let [U,V]=split(p),u=dec(U,4),v=dec(V,4),K=wkey(u,false)+"/"+wkey(v,false);if(!G.has(K))G.set(K,[]);G.get(K).push([U,V,x]);}return G;});
   const mc=new Map;function met(U,V){let K=pkey(U,V);if(!mc.has(K))mc.set(K,wedgeMetric(dec(U,4),dec(V,4)));return mc.get(K);}
   let determinantChecks=0;
   for(let i=0;i<k;i++)for(let j=0;j<k;j++){
     let [Z,d]=tensors[i],e=tensors[j][1],z=0n;
     for(const [p,x] of Z){let [U,V]=split(p),[u,s]=mirror(dec(U,4)),[v,t]=mirror(dec(V,4)),a=enc(u),b=enc(v);
       for(const [c,f,y] of groups2[j].get(wkey(u,true)+"/"+wkey(v,true))||[]){z+=x*y*BigInt(s*t)*met(a,c)*met(b,f);determinantChecks++;}
     }
     assert(qs(Q(z,d*e))===qs(gram[i][j]),"independent exterior determinant Gram");
   }
   assert(gram.every((row,i)=>row.every((x,j)=>qs(x)===qs(gram[j][i]))),"Gram symmetry");
   const det=A=>A.length?A[0].reduce((s,x,j)=>qa(s,qm(qi(j%2?-1:1),qm(x,det(A.slice(1).map(r=>r.filter((_,i)=>i!==j)))))),qz):qi(1);
   let minors=gram.map((_,i)=>det(gram.slice(0,i+1).map(r=>r.slice(0,i+1))));
   assert(minors.every(x=>x[0]>0n),"positive Gram");
   result.push({label,pair_words:pairCount,columns:k,nonzero_tensor_terms:termCounts,
     full_literal_row_contributions_checked:rowChecks,all_literal_residuals_zero:true,all_archived_seed_columns_equal:true,
     transport:transportCounts,common_denominators:normDens,complete_gram:gram.map(r=>r.map(qs)),leading_minor_determinants:minors.map(qs),metric_expansion_contributions:contractions,independent_determinant_pair_checks:determinantChecks,score_credit:0});
   if(includeTensors)result[result.length-1].literal_tensors=tensors.map(([Z,d])=>[...Z].sort((a,b)=>a[0]-b[0]).map(([p,x])=>{let [u,v]=split(p);return [dec(u,4),dec(v,4),qs(Q(x,d))];}));
 }
 return {highest_weight:coords(alpha),highest_word:high,lowest_word:low,highest_line_pairing:String(norm),casimir:c2(alpha),records:result};
}
if(typeof require!=="undefined"&&typeof module!=="undefined"&&require.main===module){
 const fs=require("node:fs"),path=require("node:path"),zlib=require("node:zlib"),crypto=require("node:crypto");
 const raw=Buffer.from(fs.readFileSync(path.join(__dirname,"../f4_seventh_extension_20261212/native.b64"),"utf8"),"base64"),zip=fs.readFileSync(path.join(__dirname,"../f4_to80_20261213/data/exact.json.gz"));
 const hash=x=>crypto.createHash("sha256").update(x).digest("hex");
 if(hash(raw)!=="2246b69a5339fbeccecbdbe9551dbe863b161ac347077cf0c24eafd91c6af26b"||hash(zip)!=="c6c9808e23a8b6feb14a11ea3840e442848d9972502dcf5cb93f77f78c13e33e")throw Error("input hash");
 const includeTensors=process.argv.includes("--tensor"),labels=process.argv.slice(2).filter(x=>x!=="--tensor");if(!labels.length)throw Error("labels required");
 console.log(JSON.stringify(transportGhost(JSON.parse(zlib.gunzipSync(raw)),JSON.parse(JSON.parse(zlib.gunzipSync(zip))["exact-kernels.json"]),labels,includeTensors),null,2));
}
