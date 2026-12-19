// Full matter-source ghost-domain compatibility accounting.
// This uses only characters, exterior multiplication and the authenticated
// complete rational ghost certificate. No cochain projector is constructed.
const fs=require('fs'),crypto=require('crypto'),path=require('path');
const check=(x,m)=>{if(!x)throw Error(m||'assertion')};
const matter=JSON.parse(fs.readFileSync(path.join(__dirname,'matter-ward-character-control.json')));
const route=JSON.parse(fs.readFileSync(path.join(__dirname,'actual-matter-rhs-routes-accepted.json')));
const root=[];
for(let i=0;i<4;i++)for(let s of [-1,1]){let v=[0,0,0,0];v[i]=2*s;root.push(v)}
for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)for(let s of [-1,1])for(let t of [-1,1]){let v=[0,0,0,0];v[i]=2*s;v[j]=2*t;root.push(v)}
for(let i=0;i<16;i++)root.push(Array.from({length:4},(_,j)=>i>>j&1?1:-1));
const simple=[[0,2,-2,0],[0,0,2,-2],[0,0,0,2],[1,-1,-1,-1]],dot=(x,y)=>x.reduce((a,v,i)=>a+v*y[i],0),label=v=>simple.map(a=>2*dot(v,a)/dot(a,a)),sr=simple.map(label),weights=root.map(label).concat(Array.from({length:4},()=>[0,0,0,0]));
check(root.length===48&&new Set(root.map(x=>x.join())).size===48);
const enc=v=>v.reduce((s,x)=>128*s+x,0),dec=k=>{let v=[];for(let j=0;j<4;j++){let d=((k+64)%128+128)%128-64;v.unshift(d);k=(k-d)/128}check(k===0);return v};
const add=(A,k,x)=>{let z=(A.get(k)||0)+x;check(Number.isSafeInteger(z));if(z)A.set(k,z);else A.delete(k)},ext=Array.from({length:6},()=>new Map());ext[0].set(0,1);
for(const w of weights)for(let d=5;d>=1;d--)for(const [k,x] of ext[d-1])add(ext[d],k+enc(w),x);
const conv=(A,B)=>{let C=new Map();for(let [i,x] of A)for(let [j,y] of B){check(Number.isSafeInteger(x*y));add(C,i+j,x*y)}return C};
let rawGhost=conv(ext[4],ext[4]),adjacent=conv(ext[3],ext[5]),spin=new Map(rawGhost);
for(let [k,x] of adjacent)add(spin,k,-x);
check([...spin.values()].every(x=>x>0));
function highest(A){let H=new Map();for(let [k,c] of A){let v=dec(k).map(x=>x+1),s=1,n=0;while(!v.includes(0)&&v.some(x=>x<0)){let j=v.findIndex(x=>x<0);v=v.map((x,i)=>x-v[j]*sr[j][i]);s=-s;check(++n<=48)}if(!v.includes(0))add(H,enc(v.map(x=>x-1)),s*c)}return H}
let ha=highest(rawGhost),hs=highest(spin);const total=A=>[...A.values()].reduce((s,x)=>s+BigInt(x),0n);
let orbit=new Map([['1,1,1,1',{v:[1,1,1,1],s:1}]]),queue=[...orbit.values()];
for(let q of queue)for(let j=0;j<4;j++){let v=q.v.map((x,i)=>x-q.v[j]*sr[j][i]),s=-q.s,k=v.join();if(!orbit.has(k)){let z={v,s};orbit.set(k,z);queue.push(z)}else check(orbit.get(k).s===s)}
check(queue.length===1152);
function alternant(ch,w){return queue.reduce((s,z)=>s+z.s*(ch.get(enc(w.map((y,i)=>y+1-z.v[i])))||0),0)}
let raw=0n,sing=0n,rows=[];
for(let x of matter.records){let k=enc(x.weight),u=ha.get(k)||0,v=hs.get(k)||0;check(alternant(rawGhost,x.weight)===u);check(alternant(spin,x.weight)===v);raw+=BigInt(x.free)*BigInt(u);sing+=BigInt(x.free)*BigInt(v);rows.push({type:x.type,matter_copies:x.free,raw_ghost_copies:u,spin_ghost_copies:v})}
check(raw===11554367n&&sing===2321988n&&route.all_highest_paired_coordinates===85646);
check(rows.filter(x=>x.spin_ghost_copies).length===117&&rows.filter(x=>x.raw_ghost_copies).length===134);
// The marked determinant presentation is spanning, not free: Pieri
// adds (2,2,2,1) to the actual seven-scalar shape (3,2,2).
// Check the original character and all inter-mark flavour relations by
// exact Schur-character subtraction, without applying any cochain map.
const sub=(A,B)=>{let C=new Map(A);for(let [k,x] of B)add(C,k,-x);return C};
const present=conv(sub(conv(ext[3],ext[3]),conv(ext[2],ext[4])),conv(ext[1],ext[1]));
const extra=conv(sub(conv(ext[3],ext[4]),conv(ext[2],ext[5])),ext[1]);
const native=sub(present,extra),hp=highest(present),he=highest(extra),hn=highest(native);
check(hp.size===160&&hn.size===159&&he.size===149);
check(rows.every(x=>hp.get(enc(matter.records.find(y=>y.type===x.type).weight))===x.matter_copies));
check([...hn.values()].every(x=>x>0)&&[...he.values()].every(x=>x>0));
const pair=(A,B)=>[...A].reduce((s,[k,x])=>s+BigInt(x)*BigInt(B.get(k)||0),0n);
const nativeRaw=pair(hn,ha),nativeSpin=pair(hn,hs);
check(total(native)===218061389520n&&total(extra)===131913680080n);
check(nativeRaw===6938988n&&nativeSpin===1395888n);
check(raw-nativeRaw===pair(he,ha)&&sing-nativeSpin===pair(he,hs));
let post=BigInt(route.all_highest_paired_coordinates),certificate_verified=false,nativePost=null;
if(process.argv[2]){
 const data=fs.readFileSync(process.argv[2]);check(crypto.createHash('sha256').update(data).digest('hex')==='75c2103c137bc11427a3a3fa388ad89c0406bcec80d9587284e9098369eff98c');
 let c=JSON.parse(data);check(c.all_rational_reconstructions_succeeded&&c.records.length===190);
 let g=new Map(c.records.map(x=>[x.weight.join(''),x]));
 check(g.size===190&&c.records.reduce((s,x)=>s+x.kernel_dim*x.scalar_copies,0)===30112);
 let n=0n,active=0;nativePost=0n;
 for(let x of rows){let v=g.get(x.type)?.kernel_dim||0;check(v<=x.spin_ghost_copies);x.complete_ghost_copies=v;x.native_matter_copies=hn.get(enc(matter.records.find(y=>y.type===x.type).weight))||0;n+=BigInt(v)*BigInt(x.matter_copies);nativePost+=BigInt(v)*BigInt(x.native_matter_copies);if(v)active++}
 check(active===97&&n===post&&nativePost<=post);certificate_verified=true;
}
// An ordered colour word is an exterior word; duplicate colour is zero.
// With at most three additional colours per species, three gap positions
// suffice to represent every order/equality pattern relative to the
// original first-ghost spectators. No bracket coefficient is specialized.
const prod=(a,b)=>{if(a.some(x=>b.includes(x)))return null;let s=1;for(let x of a)for(let y of b)if(x>y)s=-s;return [a.concat(b).sort((x,y)=>x-y),s]},
mul=(a,b)=>{if(!a||!b)return null;let z=prod(a[0],b[0]);return z?[z[0],z[1]*a[1]*b[1]]:null},w=a=>[a,1];
let count=0,nonzero=0,zero=0,sign_cases=[];
for(let typ of [[0,0],[0,1],[1,1]]){let n=[4-typ.filter(x=>x===0).length,4-typ.filter(x=>x===1).length],counts=[];
for(let k=0;k<2;k++){let S=Array.from({length:n[k]},(_,i)=>4*i+3),N=4*n[k]+3,b=4-n[k],choices=b===0?[[]]:b===1?Array.from({length:N},(_,i)=>[i]):Array.from({length:N},(_,i)=>Array.from({length:N-i-1},(_,j)=>[i,i+j+1])).flat();let c=0;
for(let B of choices)for(let p=0;p<N;p++){let lhs=mul(w([p]),mul(w(B),w(S))),rhs=mul(mul(w([p]),w(B)),w(S)),alt=mul(w(B),mul(w([p]),w(S)));if(alt)alt[1]*=(-1)**B.length;check(JSON.stringify(lhs)===JSON.stringify(rhs)&&JSON.stringify(lhs)===JSON.stringify(alt));c++;if(lhs)nonzero++;else zero++}
counts.push(c);count+=c}sign_cases.push({type:typ,checks:counts})}
check(count===1698&&nonzero===798&&zero===900);
let out={scope:'Full matter source: ghost compatibility is a row identity, not a differential rank',raw_ghost_dimension:String(total(rawGhost)),spin_ghost_dimension:String(total(spin)),raw_ghost_highest_types:ha.size,spin_ghost_highest_types:hs.size,weyl_elements:queue.length,weyl_coefficient_checks:2*rows.length,raw_matter_invariants:Number(raw),spin_singlet_matter_invariants:Number(sing),complete_ghost_paired_matter_coordinates:Number(post),ghost_bracket_image_matter_dimension:Number(sing-post),dotted_nonsinglet_matter_dimension:Number(raw-sing),native_matter_colour_dimension:String(total(native)),native_raw_matter_invariants:Number(nativeRaw),native_spin_singlet_matter_invariants:Number(nativeSpin),native_complete_ghost_paired_matter_coordinates:nativePost===null?null:Number(nativePost),native_ghost_bracket_image_matter_dimension:nativePost===null?null:Number(nativeSpin-nativePost),certificate_verified,exterior_order_checks:count,exterior_nonzero:nonzero,exterior_zero:zero,sign_cases,rows,score_credit:0};
console.log(JSON.stringify(out,null,2));
