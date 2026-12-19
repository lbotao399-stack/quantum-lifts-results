function blockedControl(){
 const p=1000003n,p2=1000033n, abs=x=>x<0n?-x:x;
 const gcd=(a,b)=>{a=abs(a);b=abs(b);while(b){[a,b]=[b,a%b]}return a};
 const mod=(x,p)=>(x%p+p)%p;
 const inv=(x,p)=>{let a=mod(x,p),b=p-2n,r=1n;while(b){if(b&1n)r=r*a%p;a=a*a%p;b>>=1n}return r};
 const tr=A=>A[0].map((_,j)=>A.map(r=>r[j]));
 const mul=(A,B)=>A.map(r=>tr(B).map(c=>r.reduce((s,x,i)=>s+x*c[i],0n)));
 const eq=(A,B)=>A.every((r,i)=>r.every((x,j)=>x===B[i][j]));
 const sub=(A,I,J)=>I.map(i=>J.map(j=>A[i][j]));
 const ids=n=>Array.from({length:n},(_,i)=>i);
 function piv(A,p){A=A.map(r=>r.map(x=>mod(x,p)));let k=0,out=[];for(let j=0;j<A[0].length&&k<A.length;j++){let i=A.findIndex((r,t)=>t>=k&&r[j]!==0n);if(i<0)continue;[A[i],A[k]]=[A[k],A[i]];A[k]=A[k].map(x=>x*inv(A[k][j],p)%p);for(let t=k+1;t<A.length;t++){let b=A[t][j];A[t]=A[t].map((x,c)=>mod(x-b*A[k][c],p))}out.push(j);k++}return out}
 function exactRank(A){A=A.map(r=>r.slice());let k=0;for(let j=0;j<A[0].length&&k<A.length;j++){let i=A.findIndex((r,t)=>t>=k&&r[j]!==0n);if(i<0)continue;[A[i],A[k]]=[A[k],A[i]];for(let t=k+1;t<A.length;t++){let b=A[t][j],a=A[k][j];if(b){let v=A[t].map((x,c)=>a*x-b*A[k][c]);let g=v.reduce(gcd,0n);A[t]=g?v.map(x=>x/g):v}}k++}return k}
 function det(A){if(!A.length)return 1n;A=A.map(r=>r.slice());let sign=1n,prev=1n;for(let k=0;k<A.length-1;k++){let i=A.findIndex((r,t)=>t>=k&&r[k]!==0n);if(i<0)return 0n;if(i!==k){[A[i],A[k]]=[A[k],A[i]];sign=-sign}let a=A[k][k];for(let i=k+1;i<A.length;i++){for(let j=k+1;j<A.length;j++){let v=a*A[i][j]-A[i][k]*A[k][j];if(v%prev)throw Error("Bareiss");A[i][j]=v/prev}A[i][k]=0n}prev=a}return sign*A.at(-1).at(-1)}
 function adj(A){return A.map((_,i)=>A.map((_,j)=>((i+j)%2?-1n:1n)*det(A.filter((_,t)=>t!==j).map(r=>r.filter((_,t)=>t!==i)))))}
 let checks=0,solves=0,cols=0,rows=0,corruptions=0,bad=0,full=0;
 function verify(R,S,J,byCols,block){
   let I=ids(R.length).filter(i=>!S.includes(i)),K=ids(R[0].length).filter(j=>!J.includes(j));
   if(!S.length)return R.every(r=>r.every(x=>x===0n));
   const C=sub(R,S,J),d=det(C),A=adj(C);
   if(!d)throw Error("singular");
   if(!I.length||!K.length){full++;return true}
   if(byCols)cols++;else rows++;
   const rhs=byCols?K:I,other=byCols?I:K;
   for(let lo=0;lo<rhs.length;lo+=block){
     let b=rhs.slice(lo,lo+block),B=byCols?sub(R,S,b):tr(sub(R,b,J));
     let X=mul(byCols?A:tr(A),B);
     if(!eq(mul(byCols?C:tr(C),X),B.map(r=>r.map(x=>x*d))))throw Error("bad solve");
     solves+=B.length*B[0].length;
     for(let k=0;k<other.length;k+=3){
       let t=other.slice(k,k+3),L=byCols?mul(sub(R,t,J),X):mul(tr(X),sub(R,S,t));
       let D=(byCols?sub(R,t,b):sub(R,b,t)).map(r=>r.map(x=>x*d));
       checks+=D.length*D[0].length;
       if(!eq(L,D))return false;
     }
   }
   return true
 }
 let state=20261215n;const rand=()=>{state=(1664525n*state+1013904223n)%4294967296n;return state%19n-9n};
 const mats=[[[1n,0n,0n],[0n,p,0n],[1n,p,0n]],[[0n,0n],[0n,0n]],[[p,0n],[0n,p]],[[2n,3n],[4n,6n]]];
 for(let [m,n,r] of [[4,7,2],[8,3,2],[12,11,5],[3,9,3],[8,8,8],[14,6,4],[6,14,4]])for(let v=0;v<12;v++){
   let L=Array.from({length:m},()=>Array.from({length:r},rand)),T=Array.from({length:r},()=>Array.from({length:n},rand));
   mats.push(mul(L,T).map((row,i)=>row.map(x=>x*BigInt(i+1)*(v===0?10n**80n+BigInt(i+1):1n))));
 }
 for(let R of mats){
   let S=piv(tr(R),p),J=S.length?piv(S.map(i=>R[i]),p):[];
   if(!verify(R,S,J,true,2)){bad++;S=piv(tr(R),p2);J=S.length?piv(S.map(i=>R[i]),p2):[]}
   if(S.length!==exactRank(R)||!verify(R,S,J,true,2)||!verify(R,S,J,false,2))throw Error("rank or orientation");
   let i=ids(R.length).find(i=>!S.includes(i)),j=ids(R[0].length).find(j=>!J.includes(j));
   if(S.length&&i!==undefined&&j!==undefined){let B=R.map(r=>r.slice());B[i][j]+=1n;if(verify(B,S,J,true,2)||verify(B,S,J,false,2))throw Error("corruption");corruptions++}
 }
 if(bad!==2)throw Error("missing bad-prime controls");
 return {passed:true,matrices:mats.length,complementary_positions_checked:checks,solve_positions_checked:solves,column_orientation_calls:cols,row_orientation_calls:rows,full_rank_trivial_rectangles:full,exceptional_prime_rejections:bad,corruptions_rejected_both_orientations:corruptions,scope:"Independent BigInt Bareiss/cofactor controls, not native differential rank"};
}
console.log(JSON.stringify(blockedControl(),null,2));
