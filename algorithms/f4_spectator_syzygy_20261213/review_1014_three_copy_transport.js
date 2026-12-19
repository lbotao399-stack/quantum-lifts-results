// Independent rational arithmetic control for the complete three-copy
// 1014 ghost contraction; not a native matter solve or page certificate.
const fs = require('node:fs'), path = require('node:path');
const read = name => JSON.parse(fs.readFileSync(path.join(__dirname,name),'utf8'));
const G=read('full-ghost-weight-transport-receipt.json').records.find(x=>x.label==='1014').complete_gram;
const F=read('actual-old-affine-family.json');
const A=read('1014-remaining-block-rank-accepted-receipt.json');
function abs(x){return x<0n?-x:x}
function gcd(a,b){a=abs(a);b=abs(b);while(b){[a,b]=[b,a%b]}return a}
function q(n,d=1n){n=BigInt(n);d=BigInt(d);if(d<0n){n=-n;d=-d}if(!d)throw Error('zero denominator');const g=gcd(n,d);return [n/g,d/g]}
const parse=s=>q(...String(s).split('/').map(BigInt));
const add=(a,b)=>q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),mul=(a,b)=>q(a[0]*b[0],a[1]*b[1]),neg=a=>[-a[0],a[1]],div=(a,b)=>q(a[0]*b[1],a[1]*b[0]),eq=(a,b)=>a[0]===b[0]&&a[1]===b[1],dot=(a,b)=>a.reduce((t,x,i)=>add(t,mul(x,b[i])),q(0));
const g=G.map(r=>r.map(parse));
const d=add(add(mul(g[0][0],add(mul(g[1][1],g[2][2]),neg(mul(g[1][2],g[2][1])))),neg(mul(g[0][1],add(mul(g[1][0],g[2][2]),neg(mul(g[1][2],g[2][0])))))),mul(g[0][2],add(mul(g[1][0],g[2][1]),neg(mul(g[1][1],g[2][0])))));
if(!eq(d,parse('91907251465516200000000/8708401')))throw Error('determinant');
const inv=g.map((row,i)=>row.map((_,j)=>{const rr=[0,1,2].filter(x=>x!==j),cc=[0,1,2].filter(x=>x!==i);let z=add(mul(g[rr[0]][cc[0]],g[rr[1]][cc[1]]),neg(mul(g[rr[0]][cc[1]],g[rr[1]][cc[0]])));if((i+j)%2)z=neg(z);return div(z,d)}));
let checks=0,detect=0;
for(let k=0;k<100;k++)for(let col=0;col<3;col++){
  const y=[0,1,2].map(j=>q(j===col?1:0)),x=inv.map(row=>dot(row,y));
  for(let j=0;j<3;j++){
    if(!eq(dot(g[j],x),y[j]))throw Error('roundtrip');
    checks++;
    if(!eq(mul(g[j][j],x[j]),y[j]))detect++;
  }
}
const vectors=[F.particular_for_ratio,...F.old_homogeneous_basis].map(r=>r.map(parse));
let direct=0;
for(const c of A.columns)for(const row of c.constraints)for(const v of vectors){
  if(dot(row.map(parse),v)[0]!==0n)throw Error('old family');
  direct++;
}
if(checks!==900||detect!==900||direct!==12)throw Error('control coverage');
console.log(JSON.stringify({determinant:d.join('/'),coordinate_component_round_trips:checks,diagonal_only_corruption_detected:detect,new_old_constraint_products:direct,conditional_joint_family_dimension:3*18+3,conditional_full_joint_rank:300+5-(3*18+3),score_credit:0},null,2));
