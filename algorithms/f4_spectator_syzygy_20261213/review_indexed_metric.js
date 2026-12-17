// Independent exact determinant test of the matching identity.
let state=1729;const rand=n=>{state=(Math.imul(state,1664525)+1013904223)>>>0;return state%n};
function subsets(n,k){let a=[];for(let m=0;m<(1<<n);m++){let q=[];for(let i=0;i<n;i++)if(m>>i&1)q.push(i);if(q.length===k)a.push(q)}return a}
function det(A){if(!A.length)return 1n;let s=0n;for(let j=0;j<A.length;j++)s+=(j%2?-1n:1n)*BigInt(A[0][j])*det(A.slice(1).map(r=>r.filter((_,k)=>k!==j)));return s}
function indexed(B,u){let a=new Map;function rec(i,mask,c){if(i===u.length){a.set(mask,(a.get(mask)||0n)+c);return}for(let j=0;j<B.length;j++)if(B[u[i]][j]&&!(mask>>j&1)){let inv=0;for(let k=j+1;k<B.length;k++)inv+=mask>>k&1;rec(i+1,mask|1<<j,c*BigInt(B[u[i]][j])*(inv%2?-1n:1n))}}rec(0,0,1n);return a}
let checks=0,nonzero=0,cancel=0;
for(let t=0;t<32;t++){let n=7;let B=Array.from({length:n},()=>Array.from({length:n},()=>rand(4)?0:rand(9)-4));for(let k=0;k<=5;k++){let s=subsets(n,k);for(let u of s){let a=indexed(B,u);for(let v of s){let m=v.reduce((x,j)=>x|1<<j,0),x=det(u.map(i=>v.map(j=>B[i][j])));if(x!==(a.get(m)||0n))throw Error("mismatch");checks++;if(x)nonzero++;if(a.has(m)&&!x)cancel++}}}}
if(checks!==108224||nonzero!==16144||cancel!==507)throw Error("changed controls");
console.log(JSON.stringify({checks,nonzero,cancel,method:"independent literal Laplace determinant"}));
