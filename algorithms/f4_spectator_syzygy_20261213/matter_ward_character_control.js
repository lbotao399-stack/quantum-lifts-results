// Independent exact full native matter-source character. Run with node.
function nativeMatterCharacter(){
 const check=(x,m)=>{if(!x)throw Error(m||"assertion")};
 const root=[];
 for(let i=0;i<4;i++)for(const s of [-1,1]){const v=[0,0,0,0];v[i]=2*s;root.push(v)}
 for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)for(const s of [-1,1])for(const t of [-1,1]){const v=[0,0,0,0];v[i]=2*s;v[j]=2*t;root.push(v)}
 for(let i=0;i<16;i++)root.push(Array.from({length:4},(_,j)=>((i>>j)&1)?1:-1));
 const simple=[[0,2,-2,0],[0,0,2,-2],[0,0,0,2],[1,-1,-1,-1]];
 const dot=(v,w)=>v.reduce((a,x,i)=>a+x*w[i],0);
 const label=v=>simple.map(a=>2*dot(v,a)/dot(a,a));
 const weights=root.map(label).concat(Array.from({length:4},()=>[0,0,0,0]));
 const sr=simple.map(label);check(root.length===48&&new Set(root.map(x=>x.join())).size===48);
 const enc=v=>v.reduce((s,x)=>128*s+x,0),dec=k=>{let v=[];for(let j=0;j<4;j++){const d=((k+64)%128+128)%128-64;v.unshift(d);k=(k-d)/128}check(k===0);return v};
 const add=(A,k,x)=>{const z=(A.get(k)||0)+x;check(Number.isSafeInteger(z));if(z)A.set(k,z);else A.delete(k)};
 const ext=Array.from({length:5},()=>new Map());ext[0].set(0,1);
 for(const w of weights){for(let d=4;d>=1;d--)for(const [k,x] of ext[d-1])add(ext[d],k+enc(w),x)}
 const conv=(A,B)=>{const C=new Map();for(const [i,x] of A)for(const [j,y] of B){check(Number.isSafeInteger(x*y));add(C,i+j,x*y)}return C};
 const total=A=>[...A.values()].reduce((s,x)=>{check(Number.isSafeInteger(s+x));return s+x},0);
 const square=conv(ext[1],ext[1]),ordered=conv(ext[3],ext[3]),standard=new Map(ordered);
 for(const [k,x] of conv(ext[2],ext[4]))add(standard,k,-x);
 check([...standard.values()].every(x=>x>0));
 const raw=conv(ordered,square),full=conv(standard,square),highest=new Map();
 for(const [k,c] of full){let v=dec(k).map(x=>x+1),s=1,n=0;while(!v.includes(0)&&v.some(x=>x<0)){let j=v.findIndex(x=>x<0);v=v.map((x,i)=>x-v[j]*sr[j][i]);s=-s;check(++n<=48)}
 if(!v.includes(0))add(highest,enc(v.map(x=>x-1)),s*c)}
 check([...highest.values()].every(x=>x>0));check(highest.size===160);check(total(highest)===50674);
 const rows=[...highest].map(([k,free])=>{const w=dec(k),t=w.map(x=>-x);return {type:w.join(""),weight:w,free,standard:full.get(enc(t))||0,ordered:raw.get(enc(t))||0,ward_predecessors:sr.map(a=>full.get(enc(t.map((x,i)=>x-a[i])))||0)}});
 rows.sort((a,b)=>a.type.localeCompare(b.type));
 const observed={"1113":1824,"0033":3146,"0008":1499,"0041":6346,"0114":5172,"1202":4814,"1121":3666};
 for(const [k,v] of Object.entries(observed))check(rows.find(x=>x.type===k).ordered===v,k);
 return {scope:"Complete independent character control for literal matter-source Ward equations; no lift decision",source_dimension:total(full),raw_ordered_dimension:total(raw),highest_types:highest.size,highest_copies:total(highest),cartan_matrix:sr,records:rows,score_credit:0}
}
console.log(JSON.stringify(nativeMatterCharacter(),null,2));
