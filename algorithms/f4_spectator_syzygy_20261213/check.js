// Exact independent root enumeration and conditional spectator syzygy accounting.
// Run from repository root: node algorithms/f4_spectator_syzygy_20261213/check.js
'use strict';
const fs=require('node:fs');
function calculate(old,plan){
 const check=(b,m)=>{if(!b)throw Error(m||"check failed")};
 const simple=[[0,2,-2,0],[0,0,2,-2],[0,0,0,2],[1,-1,-1,-1]];
 const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0), add=(a,b)=>a.map((x,i)=>x+b[i]),sub=(a,b)=>a.map((x,i)=>x-b[i]),scale=(a,n)=>a.map(x=>x*n),key=a=>a.join(","),vec=k=>k.split(",").map(Number);
 const inc=(m,k,v=1)=>m.set(k,(m.get(k)||0)+v);
 const equal=(a,b)=>[...new Set([...a.keys(),...b.keys()])].every(k=>(a.get(k)||0)===(b.get(k)||0));
 const roots=[];for(let i=0;i<4;i++)for(const a of [-2,2]){const x=[0,0,0,0];x[i]=a;roots.push(x)}
 for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)for(const a of [-2,2])for(const b of [-2,2]){const x=[0,0,0,0];x[i]=a;x[j]=b;roots.push(x)}
 for(let k=0;k<16;k++)roots.push(Array.from({length:4},(_,i)=>(k>>i&1)?1:-1));
 const label=x=>simple.map(s=>2*dot(s,x)/dot(s,s)),cartan=simple.map(label),weights=roots.map(label).concat(Array.from({length:4},()=>[0,0,0,0]));
 const orbit=seed=>{const seen=new Map([[key(seed),seed]]),queue=[seed];for(let i=0;i<queue.length;i++)for(let j=0;j<4;j++){const y=sub(queue[i],scale(cartan[j],queue[i][j]));if(!seen.has(key(y))){seen.set(key(y),y);queue.push(y)}}return queue};
 const orbitWeights=[...orbit([1,0,0,0]),...orbit([0,0,0,1]),...Array.from({length:4},()=>[0,0,0,0])];
 const count=xs=>{const m=new Map();for(const x of xs)inc(m,key(x));return m};check(equal(count(weights),count(orbitWeights)),"root enumeration vs reflection");
 const coords=x=>{const c4=x[0],c1=(x[1]+c4)/2,c2=(x[2]+c4)/2+c1,c3=(x[3]+c4)/2+c2;return [c1,c2,c3,c4]};
 const positive=roots.filter(x=>coords(x).every(v=>v>=0));check(roots.length===48&&positive.length===24);
 const coroots=positive.map(x=>coords(x).map((c,i)=>c*dot(simple[i],simple[i])/dot(x,x)));
 const dim=l=>{let n=1n,d=1n;for(const c of coroots){n*=BigInt(dot(c,l.map(x=>x+1)));d*=BigInt(c.reduce((a,b)=>a+b,0))}check(n%d===0n);return Number(n/d)};
 check(dim([1,0,0,0])===52&&dim([0,0,0,1])===26);
 const exterior=(ws)=>{const e=Array.from({length:5},()=>new Map());e[0].set("0,0,0,0",1);for(const w of ws)for(let k=4;k>=1;k--)for(const [v,c] of e[k-1])inc(e[k],key(add(w,vec(v))),c);return e};
 const e=exterior(orbitWeights),literal2=new Map(),literal4=new Map();for(let i=0;i<52;i++)for(let j=i+1;j<52;j++){inc(literal2,key(add(weights[i],weights[j])));for(let k=j+1;k<52;k++)for(let l=k+1;l<52;l++)inc(literal4,key(add(add(weights[i],weights[j]),add(weights[k],weights[l]))))}
 check(equal(literal2,e[2])&&equal(literal4,e[4]),"literal exterior vs generating recurrence");
 const total=m=>[...m.values()].reduce((a,b)=>a+b,0);
 check(total(e[2])===1326&&total(e[3])===22100&&total(e[4])===270725);
 const conv=(a,b)=>{const m=new Map();for(const [x,c] of a)for(const [y,d] of b)inc(m,key(add(vec(x),vec(y))),c*d);return m};
 const char=conv(e[3],e[3]);for(const [k,v] of conv(e[2],e[4]))inc(char,k,-v);check([...char.values()].every(x=>x>=0));
 const decomp=new Map();for(const [k,m] of char){if(!m)continue;let w=vec(k).map(x=>x+1),sign=1;const seen=new Set();while(!w.includes(0)&&w.some(x=>x<0)){check(!seen.has(key(w)));seen.add(key(w));const i=w.findIndex(x=>x<0);w=sub(w,scale(cartan[i],w[i]));sign=-sign}if(!w.includes(0))inc(decomp,key(w.map(x=>x-1)),sign*m)}
 const full=plan.complete_spectator_decomposition;check(equal(decomp,new Map(full.map(x=>[key(x.weight),x.copies]))),"complete spectator character");
 const q=old.scalar_quotient_copies;const decomposition=full.map(v=>({weight:v.weight,full_copies:v.copies,unconstrained_copies:q[v.weight.join("")]??0,dimension:dim(v.weight)}));
 for(const x of decomposition){x.bracket_copies=x.full_copies-x.unconstrained_copies;check(x.bracket_copies>=0)}
 check(decomposition.filter(x=>x.unconstrained_copies).length===Object.keys(q).length);
 const sums=decomposition.reduce((acc,x)=>[acc[0]+x.full_copies*x.dimension,acc[1]+x.unconstrained_copies*x.dimension,acc[2]+x.bracket_copies*x.dimension,acc[3]+x.full_copies,acc[4]+x.unconstrained_copies,acc[5]+x.bracket_copies],[0,0,0,0,0,0]);
 check(JSON.stringify(sums)===JSON.stringify([129428650,88430447,40998203,202,42,160]));
 const marked=conv(count(orbitWeights),e[2]);const marked2=new Map();for(const w of weights)for(const [k,v] of literal2)inc(marked2,key(add(w,vec(k))),v);check(equal(marked,marked2),"marked factor independently counted");
 const rows=plan.output_checks.map(o=>{let n=0,z=0;for(const v of decomposition){const c=marked.get(key(sub(o.weight,v.weight)))||0;n+=v.full_copies*c;z+=v.unconstrained_copies*c}check(n===o.complete_spectator_coordinate_capacity,"native output capacity");const ext=e[4].get(key(sub(o.weight,[0,0,2,0])))||0;check(ext===o.complete_exterior_four_weight_space,"native ghost capacity");return {weight:o.weight,full:n,not_covered_by_spectator_syzygy:z,covered_by_spectator_syzygy:n-z,exterior_four_weight_space:ext}});
 const tally=xs=>xs.reduce((a,o)=>[a[0]+o.full,a[1]+o.not_covered_by_spectator_syzygy,a[2]+o.covered_by_spectator_syzygy,a[3]+o.full*o.exterior_four_weight_space,a[4]+o.not_covered_by_spectator_syzygy*o.exterior_four_weight_space], [0,0,0,0,0]);
 // Flavor support: each of j+1 inputs has at least one Taylor slot;
 // the total excess over the letter count is at most two in A, at most
 // one in Q0 A. Enumerate all excess distributions, not a chosen letter.
 const support=[];for(let j=2;j<=4;j++){for(const excess of [1,2]){let patterns=0,maximum=0;const enumerate=(remaining,slots,flavor)=>{if(!slots){patterns++;maximum=Math.max(maximum,flavor);return}for(let k=0;k<=remaining;k++)enumerate(remaining-k,slots-1,flavor+1+k)};enumerate(excess,j+1,0);check(maximum===j+1+excess&&maximum<3*j);support.push({order:j,excess,patterns,maximum_flavor_slots:maximum,required_flavor_slots:3*j})}}
 return {scope:"complete F4 third source; conditional row syzygy after literal matter matching, not a differential rank",root_checks:{roots:48,positive:24,adjoint:52,short_fundamental:26,exterior_weights_checked:[2,4],complete_spectator_character_checked:true},spectator_dimensions:sums.slice(0,3),spectator_copies:sums.slice(3),spectator_types:[full.length,decomposition.filter(x=>x.unconstrained_copies).length,decomposition.filter(x=>x.bracket_copies).length],capacity_column_order:["full","not_covered_by_spectator_syzygy","covered_by_spectator_syzygy","full_times_exterior_weight_dimension","remaining_times_exterior_weight_dimension"],all_output_capacity:tally(rows),nonzero_exterior_output_capacity:tally(rows.filter(x=>x.exterior_four_weight_space)),pilot:rows.find(x=>x.weight.join("")==="1006"),output_rows:rows,complete_spectator_decomposition:decomposition,support_checks:support,original_unknowns_retained:30117,all_equations_retained:true,score_credit:0};
}
const paths=["algorithms/f4_seventh_extension_20261212/receipt.json","algorithms/f4_matter_extension_20261213/review_global_plan.json"];
const result=calculate(...paths.map(p=>JSON.parse(fs.readFileSync(p,'utf8'))));
const saved=JSON.parse(fs.readFileSync(__dirname+'/receipt.json','utf8'));
for(const k of Object.keys(result))if(JSON.stringify(result[k])!==JSON.stringify(saved[k]))throw Error('receipt mismatch '+k);
console.log(JSON.stringify({verified:true,spectator_dimensions:result.spectator_dimensions,spectator_copies:result.spectator_copies,nonzero_exterior_output_capacity:result.nonzero_exterior_output_capacity,pilot:result.pilot,support_checks:result.support_checks},null,2));
