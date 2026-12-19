"use strict";
function run(){
const assert=(x,m)=>{if(!x)throw Error(m)};
const pc=x=>{let k=0;while(x){x&=x-1n;k++}return k};
const bit=i=>1n<<BigInt(i), key=w=>w.join(","), unpack=k=>k.split(",").map(BigInt);
const add=(m,k,v)=>{if(!v)return;const z=(m.get(k)||0n)+v;if(z)m.set(k,z);else m.delete(k)};
function apply(m,op){let z=new Map;for(const [k,c] of m)for(const [l,d] of op(unpack(k)))add(z,l,c*d);return z}
function plus(...ms){let r=new Map;for(const m of ms)for(const [k,v] of m)add(r,k,v);return r}
function scale(m,c){return new Map([...m].filter(()=>c!==0n).map(([k,v])=>[k,v*c]))}
function eq(a,b){return a.size===b.size&&[...a].every(([k,v])=>b.get(k)===v)}
// Independent literal transfer: signs from the global exterior word in ordered column blocks.
function transfer(w,i,j,n){const m=new Map;let all=0n;for(let c=0;c<3;c++)all|=w[c]<<BigInt(c*n);
for(let a=0;a<n;a++){let s=j*n+a,t=i*n+a;if(!(all&bit(s))||(all&bit(t)))continue;
const r=all^bit(s);const sign=(pc(all&(bit(s)-1n))+pc(r&(bit(t)-1n)))%2?-1n:1n;
const out=r|bit(t),mask=bit(n)-1n;add(m,key([out&mask,(out>>BigInt(n))&mask,(out>>BigInt(2*n))&mask]),sign)}
return m}
// Compact same-degree exchange: each replacement uses local exterior signs only.
function replace(w,a,b){if(!(w&bit(b)))return null;let r=w^bit(b);if(r&bit(a))return null;
return [r|bit(a),(pc(w&(bit(b)-1n))+pc(r&(bit(a)-1n)))%2?-1n:1n]}
function occupied(w){let a=[];for(let i=0;w;i++,w>>=1n)if(w&1n)a.push(i);return a}
function omega(w,i,j){let m=new Map;for(let b of occupied(w[i]))for(let a of occupied(w[j])){const u=replace(w[i],a,b),v=replace(w[j],b,a);if(!u||!v)continue;let z=w.slice();z[i]=u[0];z[j]=v[0];add(m,key(z),u[1]*v[1])}return m}
function basis(w){return new Map([[key(w),1n]])}
function double(w,i,j,n){return apply(transfer(w,j,i,n),v=>transfer(v,i,j,n))}
function compact(w){return plus(scale(basis(w),12n),scale(omega(w,0,2),-2n),scale(omega(w,1,2),-2n))}
function direct(w,n){return plus(double(w,0,2,n),double(w,2,0,n),double(w,1,2,n),double(w,2,1,n))}
let checks={pair:0,compact:0,commute:0};
function test(w,n,commute=true){for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(i!==j){
assert(eq(double(w,i,j,n),plus(scale(basis(w),BigInt(pc(w[i]))),scale(omega(w,i,j),-1n))),"pair "+key(w));checks.pair++}
assert(eq(direct(w,n),compact(w)),"compact "+key(w));checks.compact++;
if(commute){for(let [i,j] of [[0,1],[1,0]]){
// Omega13+Omega23 (not the balanced constant) commutes on the whole unbalanced codomain too.
const op=v=>plus(omega(v,0,2),omega(v,1,2));
assert(eq(apply(op(w),v=>transfer(v,i,j,n)),apply(transfer(w,i,j,n),op)),"commutator "+key(w));checks.commute++}}}
let triples=[];for(let x=0n;x<32n;x++)if(pc(x)===3)triples.push(x);
for(let a of triples)for(let b of triples)for(let c of triples)test([a,b,c],5);
let small={...checks};
let patterns=0;
// All membership patterns of the three 3-subsets; each pattern has at most 9 occupied colours.
function enumerate(k,rem,counts){if(k===8){if(rem.some(x=>x))return;patterns++;
for(let labels of [[0,1,2,3,4,5,6,7,8],[51,17,39,2,28,0,49,11,34],[34,11,49,0,28,2,39,17,51]]){
let w=[0n,0n,0n],at=0;for(let s=1;s<8;s++)for(let t=0;t<counts[s-1];t++){let a=labels[at++];for(let c=0;c<3;c++)if(s&(1<<c))w[c]|=bit(a)}
assert(w.every(x=>pc(x)===3),"pattern size");test(w,52)}return}
let lim=3;for(let c=0;c<3;c++)if(k&(1<<c))lim=Math.min(lim,rem[c]);
for(let v=0;v<=lim;v++)enumerate(k+1,rem.map((r,c)=>r-((k&(1<<c))?v:0)),[...counts,v])}
enumerate(1,[3,3,3],[]);
let actual={pair:checks.pair-small.pair,compact:checks.compact-small.compact,commute:checks.commute-small.commute};
return {small_full_domain:{colours:5,basis_words:1000,...small},native_incidence_orbits:{colours:52,patterns,relabellings_each:3,...actual},all_exact_integer:true,all_pass:true,scope:"operator identity and commutators, not F4 augmented rank or differential"};
}
console.log(JSON.stringify(run(), null, 2));
