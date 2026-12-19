// Independent root and weight-convolution check of exact terminal support.
function compute(fullText){
 const assert=(v,s)=>{if(!v)throw Error(s)};
 const simple=[[0,2,-2,0],[0,0,2,-2],[0,0,0,2],[1,-1,-1,-1]];
 const dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0),key=a=>a.join(","),lab=v=>simple.map(s=>2*dot(v,s)/dot(s,s));
 const roots=[];
 for(let i=0;i<4;i++)for(let a of [-2,2]){let v=[0,0,0,0];v[i]=a;roots.push(v)}
 for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)for(let a of [-2,2])for(let c of [-2,2]){let v=[0,0,0,0];v[i]=a;v[j]=c;roots.push(v)}
 for(let n=0;n<16;n++)roots.push(Array.from({length:4},(_,i)=>(n>>i&1)?1:-1));
 const A=simple.map(lab),R=new Set(roots.map(v=>key(lab(v))));
 assert(R.size===48,"48 distinct roots");
 function orbit(start){let seen=new Map,queue=[start];seen.set(key(start),start);for(let i=0;i<queue.length;i++)for(let j=0;j<4;j++){
   let v=queue[i],u=v.map((a,k)=>a-v[j]*A[j][k]);if(!seen.has(key(u))){seen.set(key(u),u);queue.push(u)}
 }return seen}
 const long=orbit(A[0]),short=orbit(A[2]);
 assert(long.size===24&&short.size===24&&[...long.keys()].every(k=>!short.has(k)),"Weyl orbit sizes");
 assert([...long.keys(),...short.keys()].every(k=>R.has(k)),"independent Weyl-root enumeration");
 const W=[...roots.map(lab),...Array.from({length:4},()=>[0,0,0,0])];
 const mult=new Map;for(let v of W)mult.set(key(v),(mult.get(key(v))||0)+1);
 const old=fullText.trim().split(/\n/).map(l=>{let [t,g,s,e]=l.trim().split(/\s+/);return {t,g:+g,s:+s,e:+e}}).filter(x=>x.g);
 assert(old.length===35&&old.reduce((s,v)=>s+v.g*v.s,0)===239,"full old coordinate inventory");
 const records=[];let checks=0;
 for(const label of ["0008","1015","1104","0024","0015","1014","2004","0104","0006"]){
   let a=label.split("").map(Number),B=[];
   for(let o of old){
     let t=o.t.split("").map(Number),n=0;
     for(let u of W)for(let v of W)if(a.every((z,i)=>z+u[i]+v[i]===t[i]))n++;
     let n2=0;for(let [u,m] of mult){let v=u.split(",").map(Number);n2+=m*(mult.get(key(t.map((z,i)=>z-a[i]-v[i])))||0);}
     assert(n===n2,"independent weight convolution");checks++;
     if(n)B.push({block:o.t,terminal_mark_pairs:n,old_coordinates:o.g*o.s});
   }
   records.push({label,old_blocks:B,possible_old_coordinates:B.reduce((s,z)=>s+z.old_coordinates,0),terminal_pairs:B.reduce((s,z)=>s+z.terminal_mark_pairs,0)});
 }
 assert(records[0].old_blocks.map(x=>x.block).join(",")==="0006,2004","archived bounded factor control");
 return {scope:"necessary terminal mark support for complete old covector recurrence; not a cochain rank or a differential",roots:R.size,independent_weyl_orbits:[long.size,short.size],old_blocks:old.length,old_coordinates:239,independent_pair_count_checks:checks,records,score_credit:0};
}
if(require.main===module){const fs=require('node:fs'),path=require('node:path');console.log(JSON.stringify(compute(fs.readFileSync(path.join(__dirname,'../f4_seventh_extension_20261212/full.txt'),'utf8')),null,2));}
