// Independent rational recurrence vs integer transpose transport.
'use strict';
const assert=require('node:assert/strict');
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b){[a,b]=[b,a%b]}return a}
function rat(a,b=1n){assert(b!==0n);if(b<0n){a=-a;b=-b}const g=gcd(a,b);return [a/g,b/g]}
const add=(a,b)=>rat(a[0]*b[1]+b[0]*a[1],a[1]*b[1]);
const mul=(a,b)=>rat(a[0]*b[0],a[1]*b[1]);
const lcm=(a,b)=>a/gcd(a,b)*b;
let rng=17122026n;
function next(n){rng=(rng*1664525n+1013904223n)%4294967296n;return Number(rng%BigInt(n))}
function coeff(){return BigInt(next(13)-6)}
let trials=0,checks=0,edges=0,cancellations=0,dead=0,nonintegral=0;
for(let t=0;t<512;t++){
  const N=12+next(49), width=1+next(8);
  const base=Array.from({length:N},(_,i)=>i<4?Array.from({length:width},()=>rat(coeff(),BigInt(1+next(17)))):null);
  const adj=Array.from({length:N},(_,i)=>i<4?[]:Array.from({length:next(8)},()=>[next(i),coeff()]));
  const divisors=Array.from({length:N},()=>BigInt(1+next(37)));
  const direct=base.slice();
  for(let i=4;i<N;i++)direct[i]=Array.from({length:width},(_,k)=>adj[i].reduce((s,[j,c])=>add(s,mul(direct[j][k],rat(c,divisors[i]))),rat(0n)));
  const D=Array(N).fill(0n), M=Array.from({length:N},()=>[]);
  const integerBase=Array(4);
  for(let i=0;i<4;i++){D[i]=base[i].reduce((s,q)=>lcm(s,q[1]),1n);integerBase[i]=base[i].map(q=>q[0]*(D[i]/q[1]))}
  for(let i=4;i<N;i++){let L=1n;const routes=adj[i].filter(([j,c])=>D[j]&&c);if(!routes.length){dead++;continue}for(const [j] of routes)L=lcm(L,D[j]);D[i]=L*divisors[i];M[i]=routes.map(([j,c])=>[j,c*(L/D[j])])}
  for(let v=0;v<8;v++){
    const inputs=Array.from({length:1+next(2*N)},()=>[next(N),rat(coeff(),BigInt(1+next(23)))]);
    const [j,c]=inputs[0];inputs.push([j,rat(-c[0],c[1])]);
    let S=1n;const scaled=inputs.filter(([i,q])=>D[i]&&q[0]).map(([i,q])=>[i,rat(q[0],q[1]*D[i])]);
    for(const [i,q] of scaled)S=lcm(S,q[1]);
    const w=Array(N).fill(0n);
    function accumulate(i,c){let old=w[i];w[i]+=c;if(old&&c&&!w[i])cancellations++}
    for(const [i,q] of scaled)accumulate(i,q[0]*(S/q[1]));
    for(let i=N-1;i>=4;i--)if(w[i])for(const [j,c] of M[i]){accumulate(j,c*w[i]);edges++}
    for(let k=0;k<width;k++){
      const x=rat(integerBase.reduce((s,row,i)=>s+w[i]*row[k],0n),S);
      const y=inputs.reduce((s,[i,q])=>add(s,mul(q,direct[i][k])),rat(0n));
      assert.deepEqual(x,y);checks++;if(x[1]!==1n)nonintegral++;
    }
    trials++;
  }
}
console.log(JSON.stringify({dags:512,trials,checks,edges,cancellations,dead,nonintegral}));
