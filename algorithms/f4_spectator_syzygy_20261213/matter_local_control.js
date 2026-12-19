// Complete native local matter map: exact transpose, Casimir, and right inverse.
const fs=require('node:fs'),zlib=require('node:zlib'),crypto=require('node:crypto'),path=require('node:path');
function check(data){
 const N=52,L=N*N,assert=(q,msg)=>{if(!q)throw Error(msg||"assert")},eq=(a,b,msg)=>assert(a===b,msg+": "+a+" != "+b);
 const B=Array.from({length:N},()=>Array(N).fill(0)),D=Array.from({length:N},()=>Array(N).fill(0)),br=Array.from({length:N},()=>Array.from({length:N},()=>[]));
 for(const [a,b,row] of data.brackets){br[a][b]=row.map(([i,v])=>[i,Number(v)]);br[b][a]=row.map(([i,v])=>[i,-Number(v)]);}
 for(const [i,j,v] of data.metric)B[i][j]=Number(v);
 for(const [i,j,v] of data.inverse){const [a,b="1"]=String(v).split("/");D[i][j]=2*Number(a)/Number(b);assert(Number.isSafeInteger(D[i][j]),"half metric");}
 const sparse=a=>a.map(row=>row.flatMap((v,i)=>v?[[i,v]]:[])),Bs=sparse(B),Ds=sparse(D);
 for(let i=0;i<N;i++)for(let j=0;j<N;j++)eq(D[i].reduce((z,x,k)=>z+x*B[k][j],0),i===j?2:0,"inverse");
 const add=(m,k,x)=>{if(x){const z=(m.get(k)||0)+x;assert(Number.isSafeInteger(z),"integer overflow");if(z)m.set(k,z);else m.delete(k);}};
 const acc=(m,row,s)=>{if(s)for(const [k,v] of row)add(m,k,s*v);};
 const equal=(x,y,label)=>{eq(x.size,y.size,label+" size");for(const [k,v] of x)eq(v,y.get(k)||0,label+" coeff");};
 const pair=(a,b)=>a*N+b, word=(a,b,c)=>(a*N+b)*N+c, triples=[],tripleIndex=new Map;
 for(let a=0;a<N;a++)for(let b=a+1;b<N;b++)for(let c=b+1;c<N;c++){tripleIndex.set(word(a,b,c),triples.length);triples.push([a,b,c]);}
 const wedge=(a,b,c)=>{if(a===b||a===c||b===c)return null;let s=(Number(a>b)+Number(a>c)+Number(b>c))%2?-1:1;let x=[a,b,c].sort((p,q)=>p-q);return [tripleIndex.get(word(...x)),s];};
 const K=triples.map(([a,b,c])=>{const out=new Map;for(const [i,v] of br[a][b])add(out,pair(i,c),v);for(const [i,v] of br[a][c])add(out,pair(i,b),-v);for(const [i,v] of br[b][c])add(out,pair(i,a),v);return out;});
 const J=Array.from({length:L},(_,i)=>new Map(br[Math.floor(i/N)][i%N]));
 const apply=(cols,x)=>{let z=new Map;for(const [i,v] of x)acc(z,cols[i],v);return z;};
 let jacobi=0;for(const k of K){eq(apply(J,k).size,0,"J K");jacobi++;}
 // Independent scaled metric transpose of the bracket, on all native pairs.
 const delta4=Array.from({length:N},()=>new Map);
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)for(const [t,v] of br[i][j])for(const [m,b] of Bs[t])for(const [a,x] of Ds[i])for(const [c,y] of Ds[j])if(a!==c)add(delta4[m],pair(Math.min(a,c),Math.max(a,c)),v*b*x*y*(a<c?1:-1));
 const Jstar4=delta4.map(row=>{let z=new Map;for(const [k,v] of row){let a=Math.floor(k/N),b=k%N;add(z,pair(a,b),v);add(z,pair(b,a),-v);}return z;});
 const Kstar4=Array.from({length:L},(_,i)=>{let a=Math.floor(i/N),s=i%N,z=new Map;for(const [k,v] of delta4[a]){let x=wedge(Math.floor(k/N),k%N,s);if(x)add(z,x[0],v*x[1]);}return z;});
 // Verify the actual transpose by independently evaluating the two metrics on K
 // and all three exterior metrics on delta(a) wedge b. Full sparse equality
 // includes every absent coefficient.
 const cov=Array.from({length:L},()=>new Map);
 for(let t=0;t<K.length;t++)for(const [k,v] of K[t])for(const [m,b] of Bs[Math.floor(k/N)])for(const [s,c] of Bs[k%N])add(cov[pair(m,s)],t,4*v*b*c);
 let transposeNonzero=0;
 for(let p=0;p<L;p++){let z=new Map;for(const [t,v] of Kstar4[p]){let [a,b,c]=triples[t];for(const [i,x] of Bs[a])for(const [j,y] of Bs[b])for(const [k,u] of Bs[c]){let q=wedge(i,j,k);if(q)add(z,q[0],v*x*y*u*q[1]);}}equal(z,cov[p],"metric transpose "+p);transposeNonzero+=z.size;}
 // A=4 K K^*. Cross-check via the full native pair Casimir, independently.
 const X=Kstar4.map(row=>apply(K,row));
 let matrixNonzero=0,jStarChecks=0;
 for(let a=0;a<N;a++)for(let b=0;b<N;b++){
   const p=pair(a,b),z=new Map;add(z,p,-36);
   for(let i=0;i<N;i++)for(const [j,d] of Ds[i])for(const [u,x] of br[i][a])for(const [v,y] of br[j][b])add(z,pair(u,v),2*d*x*y);
   acc(z,apply(Jstar4,J[p]),-1);
   equal(z,X[p],"Casimir identity "+p);
   matrixNonzero+=X[p].size;
 }
 for(let a=0;a<N;a++){equal(apply(J,Jstar4[a]),new Map([[a,-72]]),"J Jstar4");jStarChecks++;}
 // Exact full kernel of J by integer row operations, no selection operator.
 const gcd=(a,b)=>{a=Math.abs(a);b=Math.abs(b);while(b){let z=a%b;a=b;b=z;}return a;};
 const lcm=(a,b)=>Math.abs(a/gcd(a,b)*b);
 let rows=Array.from({length:N},()=>Array(L).fill(0));
 for(let p=0;p<L;p++)for(const [i,v] of J[p])rows[i][p]=v;
 const piv=[];let rk=0;
 for(let p=0;p<L&&rk<N;p++){let j=rows.findIndex((r,i)=>i>=rk&&r[p]);if(j<0)continue;[rows[rk],rows[j]]=[rows[j],rows[rk]];const pivot=rows[rk][p];for(let i=0;i<N;i++)if(i!==rk&&rows[i][p]){let v=rows[i][p],r=rows[i].map((x,k)=>pivot*x-v*rows[rk][k]);let g=r.reduce(gcd,0);assert(g>0,"unexpected dependent row");rows[i]=r.map(x=>x/g);}piv.push(p);rk++;}
 eq(rk,N,"surjective J");const free=Array.from({length:L},(_,i)=>i).filter(i=>!piv.includes(i));eq(free.length,2652,"kernel size");
 let polynomial=[1];for(const a of [108,56,36,28]){const z=Array(polynomial.length+1).fill(0);for(let j=0;j<polynomial.length;j++){z[j]+=a*polynomial[j];z[j+1]+=polynomial[j];}polynomial=z;}
 const [c0,c1,c2,c3,c4]=polynomial;eq(c4,1,"monic");
 let maxNumerator=0,maxDenominator=0,kernelChecks=0,kernelTerms=0,solutionTerms=0;
 for(const f of free){
   let den=1;for(let i=0;i<N;i++)if(rows[i][f])den=lcm(den,rows[i][piv[i]]);
   let R=new Map([[f,den]]);for(let i=0;i<N;i++)if(rows[i][f])add(R,piv[i],-den*rows[i][f]/rows[i][piv[i]]);
   eq(apply(J,R).size,0,"full kernel basis");kernelTerms+=R.size;maxDenominator=Math.max(maxDenominator,den);
   const X1=apply(X,R),X2=apply(X,X1),X3=apply(X,X2),q=new Map(X3);
   acc(q,X2,c3);acc(q,X1,c2);acc(q,R,c1);
   // Solve K H = R directly, retaining all homogeneous unknowns separately.
   const H=apply(Kstar4,q),expected=new Map;
   acc(expected,R,-c0);
   equal(apply(K,H),expected,"exact right inverse on full J kernel "+f);
   solutionTerms+=H.size;for(const [,v] of H)maxNumerator=Math.max(maxNumerator,Math.abs(v));
   kernelChecks++;
 }
 return {status:"passed",native_colours:N,complete_cube_words:triples.length,complete_pair_words:L,metric_inverse_equations:L,Jacobi_cube_columns:jacobi,transpose_full_coefficients:triples.length*L,transpose_nonzero:transposeNonzero,casimir_full_coefficients:L*L,casimir_nonzero:matrixNonzero,J_Jstar_columns:jStarChecks,J_rank:rk,J_kernel_dimension:free.length,kernel_basis_nonzero:kernelTerms,scaled_operator_polynomial_ascending:polynomial,exact_right_inverse_kernel_columns:kernelChecks,exact_right_inverse_nonzero_numerators:solutionTerms,max_kernel_column_scale:maxDenominator,max_solution_numerator:maxNumerator,score_change:0};
}
const raw=Buffer.from(fs.readFileSync(path.join(__dirname,'../f4_seventh_extension_20261212/native.b64'),'utf8'),'base64');
if(crypto.createHash('sha256').update(raw).digest('hex')!=='2246b69a5339fbeccecbdbe9551dbe863b161ac347077cf0c24eafd91c6af26b')throw Error('native digest');
console.log(JSON.stringify(check(JSON.parse(zlib.gunzipSync(raw).toString('utf8'))),null,2));
