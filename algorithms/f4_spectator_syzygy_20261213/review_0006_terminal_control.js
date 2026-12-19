// Independent integer recurrence test: reverse terminal partition vs forward path sums.
let seed=20261219n;
const rand=n=>{seed=(1664525n*seed+1013904223n)%4294967296n;return Number(seed%BigInt(n))};
let checks=0;
for(const count of [7,8])for(let trial=0;trial<48;trial++){
  const n=44,m=n-count;
  const term=Array.from({length:count},()=>Array.from({length:5},()=>BigInt(rand(41)-20)));
  const edges=Array.from({length:m},(_,i)=>Array.from({length:9},()=>[i+1+rand(n-i-1),BigInt(rand(19)-9)]));
  const sums=Array.from({length:m},()=>Array(5).fill(0n));
  for(let p=0;p<4;p++){
    const v=Array.from({length:n},()=>Array(5).fill(0n));
    for(let j=p;j<count;j+=4)v[m+j]=term[j].slice();
    for(let i=m-1;i>=0;i--)for(let k=0;k<5;k++){
      for(const [j,c] of edges[i])v[i][k]+=c*v[j][k];
      sums[i][k]+=v[i][k];
    }
  }
  for(let start=0;start<m;start++){
    const u=Array(n).fill(0n);u[start]=1n;
    for(let i=start;i<m;i++)for(const [j,c] of edges[i])u[j]+=u[i]*c;
    for(let k=0;k<5;k++){
      let a=0n;
      for(let j=0;j<count;j++)a+=u[m+j]*term[j][k];
      if(a!==sums[start][k])throw Error("exact failed");
      checks++;
    }
  }
}
if(checks!==17520)throw Error("count mismatch");
console.log("TERMINAL_PARTITION_INDEPENDENT_INTEGER_CHECKS",checks);
