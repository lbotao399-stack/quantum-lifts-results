// Independent Bareiss / fraction-free control; no FLINT or native dependencies.
function run() {
  const p=1000003n, p2=1000033n;
  const abs=x=>x<0n?-x:x;
  function gcd(a,b){a=abs(a);b=abs(b);while(b){let t=a%b;a=b;b=t}return a}
  function mod(a,p){return (a%p+p)%p}
  function inv(a,p){let x=1n,b=mod(a,p),n=p-2n;while(n){if(n&1n)x=x*b%p;b=b*b%p;n>>=1n}return x}
  function tr(A){return A[0].map((_,j)=>A.map(r=>r[j]))}
  function mul(A,B){let T=tr(B);return A.map(r=>T.map(c=>r.reduce((s,x,i)=>s+x*c[i],0n)))}
  function modPiv(A,p){A=A.map(r=>r.map(x=>mod(x,p)));let k=0,out=[];for(let j=0;j<A[0].length&&k<A.length;j++){let i=A.findIndex((r,t)=>t>=k&&r[j]!==0n);if(i<0)continue;[A[i],A[k]]=[A[k],A[i]];let a=inv(A[k][j],p);A[k]=A[k].map(x=>x*a%p);for(let t=k+1;t<A.length;t++){let b=A[t][j];if(b)A[t]=A[t].map((x,c)=>mod(x-b*A[k][c],p))}out.push(j);k++}return out}
  function exactRank(A){A=A.map(r=>r.slice());let k=0;for(let j=0;j<A[0].length&&k<A.length;j++){let i=A.findIndex((r,t)=>t>=k&&r[j]!==0n);if(i<0)continue;[A[i],A[k]]=[A[k],A[i]];for(let t=k+1;t<A.length;t++){let b=A[t][j],a=A[k][j];if(b){let v=A[t].map((x,c)=>a*x-b*A[k][c]);let g=v.reduce(gcd,0n);A[t]=g?v.map(x=>x/g):v}}k++}return k}
  function det(A){if(!A.length)return 1n;A=A.map(r=>r.slice());let sign=1n,prev=1n;for(let k=0;k<A.length-1;k++){let i=A.findIndex((r,t)=>t>=k&&r[k]!==0n);if(i<0)return 0n;if(i!==k){[A[i],A[k]]=[A[k],A[i]];sign=-sign}let a=A[k][k];for(let i=k+1;i<A.length;i++){for(let j=k+1;j<A.length;j++){let v=a*A[i][j]-A[i][k]*A[k][j];if(v%prev)throw Error("nonexact Bareiss");A[i][j]=v/prev}A[i][k]=0n}prev=a}return sign*A[A.length-1][A.length-1]}
  function adj(A){let n=A.length;return A.map((_,i)=>A.map((_,j)=>((i+j)%2?-1n:1n)*det(A.filter((_,t)=>t!==j).map(r=>r.filter((_,t)=>t!==i)))))}
  function eq(A,B){return A.every((r,i)=>r.every((x,j)=>x===B[i][j]))}
  function verify(R,s,j,A,d){let B=s.map(i=>R[i]);return eq(mul(R.map(r=>j.map(k=>r[k])),mul(A,B)),R.map(r=>r.map(x=>d*x)))}
  function proposal(R,p){let s=modPiv(tr(R),p);if(!s.length)return {accepted:R.every(r=>r.every(x=>!x)),rank:0};let B=s.map(i=>R[i]),j=modPiv(B,p),C=B.map(r=>j.map(k=>r[k])),d=det(C),A=adj(C);if(!d||!eq(mul(C,A),C.map((r,i)=>r.map((_,k)=>i===k?d:0n))))throw Error("bad adjugate");return {accepted:verify(R,s,j,A,d),rank:s.length,s,j,A,d}}
  let state=20261214n;function rand(){state=(1664525n*state+1013904223n)%4294967296n;return state%19n-9n}
  let matrices=[[[1n,0n,0n],[0n,p,0n],[1n,p,0n]],[[0n,0n],[0n,0n]],[[2n,3n],[4n,6n]],[[p,0n],[0n,p]]];
  for(let [m,n,r] of [[4,7,2],[8,3,3],[12,11,5],[3,9,3],[8,8,8],[7,12,4]])for(let v=0;v<12;v++){let L=Array.from({length:m},()=>Array.from({length:r},rand)),T=Array.from({length:r},()=>Array.from({length:n},rand));let R=mul(L,T).map((row,i)=>row.map(x=>x*BigInt(i+1)));matrices.push(R)}
  let comparisons=0, bad=0, perturb=0, ranks={};
  for(let R of matrices){let a=proposal(R,p),r=exactRank(R);if(!a.accepted){bad++;a=proposal(R,p2)}if(!a.accepted||a.rank!==r)throw Error("rank disagreement");comparisons+=R.length*R[0].length;ranks[r]=(ranks[r]||0)+1;if(r&&r<R.length&&r<R[0].length){let i=R.findIndex((_,k)=>!a.s.includes(k)),j=R[0].findIndex((_,k)=>!a.j.includes(k));let C=R.map(row=>row.slice());C[i][j]+=1n;if(verify(C,a.s,a.j,a.A,a.d))throw Error("corruption accepted");perturb++}}
  if(bad!==2)throw Error("bad prime controls missing");
  return {passed:true,matrices:matrices.length,exact_positions:comparisons,exceptional_prime_rejections:bad,corruption_rejections:perturb,rank_histogram:ranks,scope:"Independent exact BigInt algebraic controls; no native rank or score credit"};
}
console.log(JSON.stringify(run(), null, 2));
