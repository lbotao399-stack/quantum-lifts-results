// Independent BigInt p-adic solve controls. No FLINT, native data, or projection.
const assert=require("node:assert/strict");
const p=1000003n;
const mod=(a,m)=>((a%m)+m)%m;
const abs=a=>a<0n?-a:a;
function gcd(a,b){a=abs(a);b=abs(b);while(b){[a,b]=[b,a%b]}return a}
function inv(a,m){let [r,s,t,u]=[m,mod(a,m),0n,1n];while(s){let q=r/s;[r,s]=[s,r-q*s];[t,u]=[u,t-q*u]}assert.equal(r,1n);return mod(t,m)}
function isqrt(a){if(a<2n)return a;let x=1n<<BigInt(Math.ceil(a.toString(2).length/2));for(;;){let y=(x+a/x)/2n;if(y>=x)return x;x=y}}
function ratrec(a,m){let b=isqrt(m/2n),r=m,s=mod(a,m),t=0n,u=1n;while(s>b){let q=r/s;[r,s]=[s,r-q*s];[t,u]=[u,t-q*u]}if(u<0n){s=-s;u=-u}if(u<=0n||u>b||abs(s)>b||gcd(s,u)!==1n||mod(s-a*u,m))return null;return [s,u]}
const zeros=(n,m)=>Array.from({length:n},()=>Array(m).fill(0n));
function mul(A,B){let C=zeros(A.length,B[0].length);for(let i=0;i<A.length;i++)for(let k=0;k<B.length;k++)for(let j=0;j<B[0].length;j++)C[i][j]+=A[i][k]*B[k][j];return C}
function inverse(A){let n=A.length,M=A.map((r,i)=>[...r.map(x=>mod(x,p)),...Array.from({length:n},(_,j)=>i===j?1n:0n)]);for(let i=0;i<n;i++){let k=M.findIndex((r,j)=>j>=i&&r[i]);if(k<0)return null;[M[k],M[i]]=[M[i],M[k]];let a=inv(M[i][i],p);M[i]=M[i].map(x=>mod(x*a,p));for(let j=0;j<n;j++)if(j!==i){let b=M[j][i];M[j]=M[j].map((x,k)=>mod(x-b*M[i][k],p))}}return M.map(r=>r.slice(n))}
function check(A,Y,B){let n=A.length,m=B[0].length;for(let j=0;j<m;j++){let d=1n;for(let k=0;k<n;k++)d=d*Y[k][j][1]/gcd(d,Y[k][j][1]);for(let i=0;i<n;i++){let v=0n;for(let k=0;k<n;k++)v+=A[i][k]*Y[k][j][0]*(d/Y[k][j][1]);if(v!==B[i][j]*d)return false}}return true}
function solve(A,B,limit=16){let V=inverse(A);if(!V)return null;let X=zeros(A.length,B[0].length),m=1n;for(let k=1;k<=limit;k++){let AX=mul(A,X);let R=B.map((r,i)=>r.map((v,j)=>{let a=v-AX[i][j];assert.equal(a%m,0n);return mod(a/m,p)}));let T=mul(V,R);X=X.map((r,i)=>r.map((v,j)=>v+m*mod(T[i][j],p)));m*=p;if(![1,2,4,8,16].includes(k))continue;let Y=X.map(r=>r.map(a=>ratrec(a,m)));if(Y.some(r=>r.some(x=>!x)))continue;if(check(A,Y,B))return {Y,k}}return null}
let seed=20261215n;function rnd(n){seed=(1664525n*seed+1013904223n)%4294967296n;return Number(seed%BigInt(n))}
let tests=0,entries=0,lifts={},corruptions=0,exceptional=0;
for(let n of [1,2,3,5,8,12])for(let size of [0,8,20,45,85,120])for(let rep=0;rep<2;rep++){
  let A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>BigInt(rnd(19)-9)+(i===j?BigInt(20*n):0n)));
  let d=(1n<<BigInt(size))+3n;if(d%p===0n)d+=1n;
  let N=Array.from({length:n},()=>Array.from({length:3},()=>BigInt(rnd(199)-99)*(1n<<BigInt(Math.floor(size/2)))));
  // A*d has an invertible modular reduction; solution exactly N/d.
  let C=A.map(r=>r.map(a=>a*d)),B=mul(A,N);
  let S=solve(C,B);assert(S);assert(check(C,S.Y,B));
  for(let i=0;i<n;i++)for(let j=0;j<3;j++){let [a,b]=S.Y[i][j];assert.equal(a*d,b*N[i][j]);entries++}
  let Y=S.Y.map(r=>r.map(x=>[...x]));Y[0][0][0]+=1n;assert(!check(C,Y,B));corruptions++;
  tests++;lifts[S.k]=(lifts[S.k]||0)+1;
}
assert.equal(solve([[p,0n],[0n,1n]],[[1n],[0n]]),null);exceptional++;
// A residue with a small but false rational candidate is never accepted.
assert.equal(solve([[1n<<100n]],[[1n]],1),null);
console.log(JSON.stringify({passed:true,matrices:tests,exact_solution_entries:entries,deliberate_corruptions_rejected:corruptions,exceptional_primes_rejected:exceptional,insufficient_precision_rejected:true,lifts}));
