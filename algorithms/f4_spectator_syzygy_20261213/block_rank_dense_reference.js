// Independent deterministic dense-field reference for the full block-rank identity.
// Run with node; this checks the mathematics, not the production F4 inputs.
const assert=require('node:assert/strict');
let seed=271828;const rng=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed};
const mod=(x,p)=>(x%p+p)%p;
function pow(x,k,p){let a=1;while(k){if(k&1)a=a*x%p;x=x*x%p;k>>=1}return a}
function rref(a,n,p){a=a.map(r=>r.slice());let i=0;const piv=[];
 for(let j=0;j<n;j++){let k=a.findIndex((r,h)=>h>=i&&r[j]!==0);if(k<0)continue;
 [a[i],a[k]]=[a[k],a[i]];const u=pow(a[i][j],p-2,p);a[i]=a[i].map(v=>v*u%p);
 for(let h=0;h<a.length;h++)if(h!==i){const c=a[h][j];a[h]=a[h].map((v,l)=>mod(v-c*a[i][l],p))}
 piv.push(j);i++}return {a,piv}}
let comparisons=0,residuals=0,old=0;
for(const p of [101,103,107])for(let t=0;t<120;t++){
 const n=3+rng()%10,s=rng()%(n+1),m=rng()%20;
 const w=Array.from({length:s},()=>Array.from({length:n},()=>rng()%p));
 const q=rref(w,n,p),f=Array.from({length:n},(_,j)=>j).filter(j=>!q.piv.includes(j));
 const K=Array.from({length:n},(_,j)=>f.map((k,l)=>j===k?1:q.piv.includes(j)?mod(-q.a[q.piv.indexOf(j)][k],p):0));
 for(const r of w)for(let j=0;j<f.length;j++){assert.equal(mod(r.reduce((a,v,i)=>a+v*K[i][j],0),p),0);residuals++}
 const b=Array.from({length:m},()=>Array.from({length:n+5},()=>rng()%p));
 const T=b.map(r=>f.map((_,j)=>mod(r.slice(0,n).reduce((a,v,i)=>a+v*K[i][j],0),p)).concat(r.slice(n)));
 const rank=rref(w.map(r=>r.concat([0,0,0,0,0])).concat(b),n+5,p).piv.length;
 assert.equal(rank,q.piv.length+rref(T,f.length+5,p).piv.length);comparisons++;old+=m*5
}
assert.deepEqual([comparisons,residuals,old],[360,3592,17370]);
console.log(JSON.stringify({comparisons,residuals,old_coefficients:old}));
