import fs from 'node:fs';
import {fileURLToPath} from 'node:url';
function calculate(route){
 const pairs=[[[5,3,3,3],[7,5]],[[4,4,3,3],[6,6]],[[4,3,3,3,1],[6,5,1]],[[3,3,3,3,2],[5,5,2]],[[3,3,3,3,1,1],[5,5,1,1]]];
 function tableau(p,w){let cells=p.flatMap((n,i)=>Array.from({length:n},(_,j)=>[i,j]));let arr=p.map(n=>Array(n).fill(-1)),left=w.slice();function rec(k){if(k===cells.length)return 1;let [i,j]=cells[k],l=j?arr[i][j-1]:-1,u=i?arr[i-1][j]:-1,c=0;for(let t=Math.max(l,u,0);t<5;t++){if(!left[t]||(l===t&&t>=2)||(u===t&&t<2))continue;left[t]--;arr[i][j]=t;c+=rec(k+1);left[t]++;}return c}return rec(0)}
 function strips(p,w){let cache=new Map();function rec(q,i){if(i<0)return +q.every(x=>x===0);let key=[i,...q].join(",");if(cache.has(key))return cache.get(key);function sub(k,z,left){if(k===q.length){if(left!==0||i<2&&z.some((x,j)=>j+1<q.length&&x<q[j+1]))return 0;return rec(z,i-1)}let low=Math.max(0,q[k]-left,i>=2?q[k]-1:0),high=Math.min(q[k],k?z[k-1]:q[k]),c=0;for(let x=low;x<=high;x++)c+=sub(k+1,[...z,x],left-q[k]+x);return c}let c=sub(0,[],w[i]);cache.set(key,c);return c}return rec(p,4)}
 const rows=route.ordered_candidates.map(c=>{let counts=pairs.map(([p,q])=>[tableau(p,c.source),tableau(q,c.target)]);if(JSON.stringify(counts)!==JSON.stringify(pairs.map(([p,q])=>[strips(p,c.source),strips(q,c.target)])))throw Error("character mismatch");let open=counts.slice(0,3).some(([s,t])=>s*t!==0),old=counts.some(([s,t])=>s*t!==0);return {source:c.source,target:c.target,raw:c.raw_charge_orbit_size,counts,full_native_chain_size:c.complete_finite_chain_size,cartan:c.excluded_by_Cartan_certificate,active_slot_bound:17-Math.max(...c.source.slice(2)),possible_before_closed_source_test:old,possible_after_closed_source_test:open}});
 // Independent exact Lie bracket witnesses in literal traceless matrix coordinates.
 const E=(i,j)=>Array.from({length:9},(_,k)=>+(k===3*i+j)),sub=(a,b)=>a.map((x,i)=>x-b[i]),mul=(a,b)=>Array.from({length:9},(_,k)=>[0,1,2].reduce((v,t)=>v+a[3*Math.floor(k/3)+t]*b[3*t+k%3],0)),br=(a,b)=>sub(mul(a,b),mul(b,a));
 const H1=sub(E(0,0),E(1,1)),H2=sub(E(1,1),E(2,2)),B=[...[[0,1],[0,2],[1,0],[1,2],[2,0],[2,1]].map(([i,j])=>E(i,j)),H1,H2];
 let bracketWitnesses=B.map(v=>{for(let i=0;i<8;i++)for(let j=0;j<8;j++){let q=br(B[i],B[j]);for(let s of [-2,-1,1,2])if(q.every((x,k)=>x===s*v[k]))return [i,j,s]}throw Error("missing bracket witness")});
 const newRows=rows.filter(x=>!x.cartan&&x.possible_before_closed_source_test&&!x.possible_after_closed_source_test),remaining=rows.filter(x=>!x.cartan&&x.possible_after_closed_source_test);
 if(newRows.length!==6||remaining.length!==5)throw Error("unexpected route");
 return {pairs,closed_source_pair_indices:[3,4],rows,newly_excluded_orbits:newRows.length,newly_excluded_raw_arrows:newRows.reduce((s,x)=>s+x.raw,0),remaining_orbits:remaining.length,remaining_raw_arrows:remaining.reduce((s,x)=>s+x.raw,0),length4_centralizer_check:{basis:B,bracketWitnesses,span_rank:8},score_change:0}
}
const route=JSON.parse(fs.readFileSync(fileURLToPath(new URL('../performance_completion_20261212/second_order_route.json',import.meta.url)),'utf8'));
const receipt=calculate(route);
if(process.argv.includes('--verify')) {const old=JSON.parse(fs.readFileSync(fileURLToPath(new URL('./closed_source_receipt.json',import.meta.url)),'utf8'));if(JSON.stringify(old)!==JSON.stringify(receipt))throw Error('receipt mismatch');}
console.log(JSON.stringify(receipt,null,2));
