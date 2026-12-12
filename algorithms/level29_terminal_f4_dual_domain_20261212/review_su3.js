// Independent literal exterior multiplication of every bracket generator.
// Node.js, integer arithmetic with products < 2^53.
const idx=[];for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(i!==j)idx.push([i,j]);idx.push([0,0],[1,1]);
const matrices=idx.map(([i,j])=>{let m=Array(9).fill(0);m[3*i+j]=1;if(i===j)m[8]=-1;return m});
const triples=[];for(let a=0;a<8;a++)for(let b=a+1;b<8;b++)for(let c=b+1;c<8;c++)triples.push([a,b,c]);
const comm=(a,b)=>Array.from({length:9},(_,k)=>{let i=Math.floor(k/3),j=k%3,v=0;for(let h=0;h<3;h++)v+=a[3*i+h]*b[3*h+j]-b[3*i+h]*a[3*h+j];return v});
const bracket=Array.from({length:8},()=>[]);for(let i=0;i<8;i++)for(let j=i+1;j<8;j++){let c=comm(matrices[i],matrices[j]);for(let t=0;t<8;t++){let [a,b]=idx[t];if(c[3*a+b])bracket[t].push([i,j,c[3*a+b]])}}
const A=Array.from({length:56},()=>Array(64).fill(0));
for(let t=0;t<8;t++)for(let c=0;c<8;c++)for(let [i,j,v] of bracket[t]){if(c===i||c===j)continue;let sorted=[i,j,c].sort((a,b)=>a-b),row=triples.findIndex(x=>x.every((n,k)=>n===sorted[k]));A[row][8*t+c]+=v*(c<i||c>j?1:-1)}
function rank(p){let m=A.map(r=>r.map(x=>(x+p)%p)),k=0;const pow=(x,n)=>{let y=1;while(n){if(n%2)y=y*x%p;x=x*x%p;n=Math.floor(n/2)}return y};for(let c=0;c<64&&k<56;c++){let i=m.findIndex((r,i)=>i>=k&&r[c]);if(i<0)continue;[m[i],m[k]]=[m[k],m[i]];let v=pow(m[k][c],p-2);for(let j=c;j<64;j++)m[k][j]=m[k][j]*v%p;for(let i=k+1;i<56;i++){let u=m[i][c];for(let j=c;j<64;j++)m[i][j]=(m[i][j]-u*m[k][j]%p+p)%p}k++}return k}
const result={rows:56,columns:64,nonzero:A.flat().filter(Boolean).length,ranks:[rank(1000003),rank(1000033)]};
if(result.nonzero!==132||result.ranks.some(x=>x!==56))throw Error("Bracket ideal rank mismatch");
console.log(JSON.stringify(result));
