// Independent full F4 exterior-weight and integer denominator plan.
// Euclidean coordinates are doubled; long-root squared length is eight.
const assert=require('node:assert/strict');
const roots=[];
for(let i=0;i<4;i++)for(let a of [-2,2]){let v=[0,0,0,0];v[i]=a;roots.push(v)}
for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)for(let a of [-2,2])for(let b of [-2,2]){let v=[0,0,0,0];v[i]=a;v[j]=b;roots.push(v)}
for(let n=0;n<16;n++)roots.push(Array.from({length:4},(_,i)=>(n>>i&1)?1:-1));
const key=v=>v.join(','),add=(a,b)=>a.map((x,i)=>x+b[i]),sub=(a,b)=>a.map((x,i)=>x-b[i]),dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0),neg=a=>a.map(x=>-x),rho=[11,5,3,1],ht=a=>dot(a,rho),positive=roots.filter(x=>ht(x)>0);
const eu=a=>[2*a[3]+2*a[0]+4*a[1]+3*a[2],2*a[0]+2*a[1]+a[2],2*a[1]+a[2],a[2]];
const c2=a=>{let x=dot(a,add(a,rho.map(x=>2*x)));assert(x%4===0);return x/4};
assert.equal(roots.length,48);assert.equal(new Set(roots.map(key)).size,48);assert.equal(positive.length,24);assert.equal(c2(eu([1,0,0,0])),18);
const A=(v,m)=>{let k=key(v);m.set(k,(m.get(k)||0)+1)};
const W=[...roots,...Array.from({length:4},()=>[0,0,0,0])],ext=Array.from({length:6},()=>new Map);ext[0].set("0,0,0,0",1);
for(let i=0;i<W.length;i++)for(let k=Math.min(i+1,5);k>0;k--)for(const [v,c] of ext[k-1]){let q=key(add(v.split(',').map(Number),W[i]));ext[k].set(q,(ext[k].get(q)||0)+c)}
const direct3=new Map,direct5=new Map;for(let i=0;i<52;i++)for(let j=i+1;j<52;j++){let a=add(W[i],W[j]);for(let k=j+1;k<52;k++){let b=add(a,W[k]);A(b,direct3);for(let l=k+1;l<52;l++){let c=add(b,W[l]);for(let m=l+1;m<52;m++)A(add(c,W[m]),direct5)}}}
for(const [d,ref] of [[3,direct3],[5,direct5]]){assert.equal(ext[d].size,ref.size);for(const [k,v] of ref)assert.equal(ext[d].get(k),v)}
assert.equal([...direct3.values()].reduce((s,x)=>s+x,0),22100);
assert.equal([...direct5.values()].reduce((s,x)=>s+x,0),2598960);
function gcd(a,b){while(b){[a,b]=[b,a%b]}return a}function lcm(a,b){return a/gcd(a,b)*b}
const records=[];for(const [degree,label] of [[3,'0000'],[3,'0002'],[3,'0100'],[3,'2000'],[3,'0020'],[5,'0103'],[5,'0030']]){
 const alpha=eu(label.split('').map(Number));const inventory=ext[degree],map=new Map;const sorted=[...inventory.keys()].map(x=>x.split(',').map(Number)).sort((a,b)=>ht(a)-ht(b));
 let edges=0,max=0,nodes=0;for(const beta of sorted){let delta=add(alpha,beta),D=0n;if(delta.every(x=>x===0))D=1n;else if(ht(delta)>0){let d=c2(alpha)-c2(neg(beta));if(d>0){let L=1n,n=0;for(const r of positive){let child=map.get(key(sub(beta,r)))||0n;if(child){L=lcm(L,child);n++;edges++}}if(n)D=BigInt(d)*L}}map.set(key(beta),D);if(D){nodes++;max=Math.max(max,D.toString(2).length)}}
 // Independent top-down memo recursion on same complete inventory.
 const M=new Map;function recur(beta){let k=key(beta);if(M.has(k))return M.get(k);if(!inventory.has(k))return 0n;let delta=add(alpha,beta),D=0n;if(delta.every(x=>x===0))D=1n;else if(ht(delta)>0){let d=c2(alpha)-c2(neg(beta));if(d>0){let vals=positive.map(r=>recur(sub(beta,r))).filter(v=>v>0n);if(vals.length)D=BigInt(d)*vals.reduce(lcm,1n)}}M.set(k,D);return D}
 for(const beta of sorted)assert.equal(recur(beta),map.get(key(beta)));
 records.push({degree,label,weights:inventory.size,reachable:nodes,edges,max_bits:max,casimir:c2(alpha)});
}
console.log(JSON.stringify({rootCount:48,positive:24,adjointCasimir:18,ext3:ext[3].size,ext5:ext[5].size,maskCounts:2621060,records,score_credit:0},null,2));
