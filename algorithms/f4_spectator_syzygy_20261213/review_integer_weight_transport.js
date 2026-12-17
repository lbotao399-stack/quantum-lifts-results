// Compare common-denominator integer transport with independent rational
// evaluation on complete weighted DAGs, including cancellations and dead ends.
const assert=require('node:assert/strict');
function abs(a){return a<0n?-a:a}
function gcd(a,b){a=abs(a);b=abs(b);while(b){[a,b]=[b,a%b]}return a}
function lcm(a,b){return a/gcd(a,b)*b}
function q(n,d=1n){assert(d!==0n);if(d<0n){n=-n;d=-d}let g=gcd(n,d);return [n/g,d/g]}
function plus(a,b){return q(a[0]*b[1]+b[0]*a[1],a[1]*b[1])}
let seed=20261217;
function rnd(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n}
let comparisons=0,edges=0,zero=0,nonintegral=0,dead=0,maxbits=0;
for(let trial=0;trial<512;trial++){
  const N=12+rnd(18), m=5;
  const nodes=Array.from({length:N},(_,i)=>{
    if(i<3)return {base:Array.from({length:m},()=>q(BigInt(rnd(29)-14),BigInt(1+rnd(17))))};
    let e=[];for(let j=0;j<i;j++)if(rnd(5)===0){let c=BigInt(rnd(15)-7);if(c)e.push([j,c])}
    return {d:BigInt(1+rnd(49)),e};
  });
  // Reference: reduced fraction arithmetic independently on every edge.
  const R=[];
  for(const x of nodes){
    if(x.base){R.push(x.base);continue;}
    let a=Array.from({length:m},()=>q(0n));
    for(const [j,c] of x.e)for(let k=0;k<m;k++)a[k]=plus(a[k],q(c*R[j][k][0],x.d*R[j][k][1]));
    R.push(a);
  }
  // Producer: denominator depends on the node, not the coordinate.
  const D=[],V=[];
  for(let i=0;i<N;i++){
    const x=nodes[i];
    if(x.base){D[i]=x.base.reduce((d,v)=>lcm(d,v[1]),1n);V[i]=x.base.map(v=>v[0]*(D[i]/v[1]));}
    else{
      let L=x.e.reduce((d,[j])=>lcm(d,D[j]),1n);D[i]=x.d*L;
      V[i]=Array(m).fill(0n);
      for(const [j,c] of x.e){assert.equal(L%D[j],0n);for(let k=0;k<m;k++)V[i][k]+=c*(L/D[j])*V[j][k];edges++}
      if(!x.e.length)dead++;
    }
    maxbits=Math.max(maxbits,D[i].toString(2).length);
    for(let k=0;k<m;k++){assert.deepEqual(q(V[i][k],D[i]),R[i][k]);comparisons++;if(!V[i][k])zero++;if(R[i][k][1]>1n)nonintegral++}
  }
}
console.log(JSON.stringify({trials:512,comparisons,edges,zero,nonintegral,dead,maxbits,passed:true,score_credit:0}));
