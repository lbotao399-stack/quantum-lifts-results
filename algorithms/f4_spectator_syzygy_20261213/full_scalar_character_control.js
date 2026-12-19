// Independent exact F4 character computation. Run from repository root:
// node algorithms/f4_spectator_syzygy_20261213/full_scalar_character_control.js
// Every integer sum/product is checked to be exactly representable.
const fs=require("fs"),assert=require("assert/strict");
const planPath=process.argv[2]||"algorithms/f4_matter_extension_20261213/global-spectator-plan.json";
const plan=JSON.parse(fs.readFileSync(planPath,"utf8"));
const roots=[];
for(let i=0;i<4;i++)for(const s of [-1,1]){const v=[0,0,0,0];v[i]=2*s;roots.push(v)}
for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)for(const s of [-1,1])for(const t of [-1,1]){const v=[0,0,0,0];v[i]=2*s;v[j]=2*t;roots.push(v)}
for(let i=0;i<16;i++)roots.push(Array.from({length:4},(_,j)=>((i>>j)&1)?1:-1));
const simple=[[0,2,-2,0],[0,0,2,-2],[0,0,0,2],[1,-1,-1,-1]];
const dot=(v,w)=>v.reduce((a,x,i)=>a+x*w[i],0);
const lab=v=>simple.map(a=>2*dot(v,a)/dot(a,a));
const w=roots.map(lab).concat(Array.from({length:4},()=>[0,0,0,0]));
const sr=simple.map(lab);
assert.equal(w.length,52);assert.equal(new Set(roots.map(x=>x.join())).size,48);
assert(w.every(x=>x.every(a=>Number.isInteger(a)&&Math.abs(a)<=4)));
// All intermediate character products contain at most nine adjoint slots.
// Thus each balanced base-128 digit has magnitude at most 36.
const base=128,encode=v=>v.reduce((x,a)=>x*base+a,0),decode=k=>{let a=[];for(let j=0;j<4;j++){const d=((k+64)%128+128)%128-64;a.unshift(d);k=(k-d)/128}assert.equal(k,0);return a};
const plus=(A,k,v)=>{const z=(A.get(k)||0)+v;assert(Number.isSafeInteger(z));A.set(k,z)};
const E=Array.from({length:6},()=>new Map());E[0].set(0,1);
for(const v of w){const k=encode(v);for(let d=5;d>0;d--)for(const [a,m] of E[d-1])plus(E[d],a+k,m)}
const con=(A,B)=>{const C=new Map();for(const [a,x] of A)for(const [b,y] of B){const v=x*y;assert(Number.isSafeInteger(v));plus(C,a+b,v)}return C};
const sum=A=>[...A.values()].reduce((a,b)=>{assert(Number.isSafeInteger(a+b));return a+b},0);
const add=(A,B,m)=>{for(const [k,v] of B)plus(A,k,m*v)};
const dec=A=>{const out=new Map();for(const [k,c] of A){if(!c)continue;let l=decode(k).map(x=>x+1),s=1,n=0;while(!l.includes(0)&&l.some(x=>x<0)){let j=l.findIndex(x=>x<0);l=l.map((x,i)=>x-l[j]*sr[j][i]);s=-s;assert(++n<=48)}if(!l.includes(0))plus(out,l.map(x=>x-1).join(),s*c)}assert([...out.values()].every(v=>v>=0));return new Map([...out].filter(([k,c])=>c!==0))};
const e33=con(E[3],E[3]),e24=con(E[2],E[4]);const S222=new Map(e33);add(S222,e24,-1);
const D222=dec(S222);
const raw=con(S222,E[3]);const DRaw=dec(raw);
const S333=new Map(con(e33,E[3]));add(S333,con(e24,E[3]),-2);add(S333,con(con(E[4],E[4]),E[1]),1);add(S333,con(con(E[2],E[2]),E[5]),1);add(S333,con(con(E[1],E[3]),E[5]),-1);
assert([...S333.values()].every(x=>x>=0));assert([...S222.values()].every(x=>x>=0));
const D333=dec(S333);
const ext3=[...dec(E[3])].sort();assert.deepEqual(ext3,["0,0,0,0","0,0,0,2","0,0,2,0","0,1,0,0","2,0,0,0"].map(k=>[k,1]));
const inputs=plan.inputs.map(x=>({weight:x.weight,raw:DRaw.get(x.weight.join())||0,final:D333.get(x.weight.join())||0,ghost:x.ghost_copies,expected_raw:x.complete_coupled_highest_columns,expected_final:x.scalar_copies}));
assert(inputs.every(x=>x.raw===x.expected_raw&&x.final===x.expected_final));
assert.equal(D333.size,190);assert.equal(D222.size,53);assert.equal(sum(DRaw),159798);assert.equal(sum(D333),16151);
const zeroKernelTypes=[...DRaw].filter(([k])=>!D333.has(k)).map(([k,raw])=>({weight:k.split(",").map(Number),raw,final:0})).sort((a,b)=>a.weight.join().localeCompare(b.weight.join()));
assert.equal(zeroKernelTypes.length,21);assert.equal(zeroKernelTypes.reduce((s,x)=>s+x.raw,0),61);
const receipt={passed:true,scope:"Independent full F4 character identity for the scalar transfer kernel; not a differential rank or native kernel coefficient certificate",root_count:48,zero_weights:4,cartan_matrix:sr,exterior_dimensions:E.map(sum),spectator_dimension:sum(S222),spectator_types:D222.size,spectator_copies:sum(D222),raw_dimension:sum(raw),raw_types:DRaw.size,raw_copies:sum(DRaw),scalar_dimension:sum(S333),scalar_types:D333.size,scalar_copies:sum(D333),active_raw:inputs.filter(x=>x.ghost>0).reduce((s,x)=>s+x.raw,0),active_final:inputs.filter(x=>x.ghost>0).reduce((s,x)=>s+x.final,0),active_raw_paired:inputs.reduce((s,x)=>s+x.raw*x.ghost,0),active_final_paired:inputs.reduce((s,x)=>s+x.final*x.ghost,0),inputs,zero_kernel_types:zeroKernelTypes,score_credit:0};
console.log(JSON.stringify(receipt,null,2));
