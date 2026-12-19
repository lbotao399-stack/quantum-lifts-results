"use strict";
function exactFactorControl(){
 const sizes=[1,2,3,4], dims=[1,2,3,5], cols=[1,2,3], copies=[1,2,3], candidates=[1,2,3];
 let comparisons=0, zero=0, crossCancelled=0, trials=0, expandedProducts=0, factoredProducts=0;
 const val=(seed,...indices)=>{let t=BigInt(seed);for(const i of indices)t=(t*97n+BigInt(i+1)*31n)%1009n;return t%23n-11n};
 for(const d of dims)for(const g of sizes)for(const c of cols)for(const cp of copies)for(const k of candidates){
   ++trials;
   const total=[0,1].map(()=>Array(cp*3*4*k).fill(0n));
   const contributions=[[],[]];
   for(let input=0;input<3;input++){
     const h=d+(input===2?1:0), n=g+(input===2?1:0), nc=c+(input===2?1:0);
     // The first two inputs are deliberately exact opposites, and share every output key.
     const seed=input===2?313:19;
     const A=(m,r,j)=>val(seed,m,r,j);
     const G=(w,r,j)=>val(seed+9,w,r,j);
     const R=(p,j,l,b)=>BigInt(input===1?-1:1)*val(seed+21,p,j,l,b);
     const term=[[],[]];let pos=0;
     for(let p=0;p<cp;p++)for(let m=0;m<3;m++)for(let w=0;w<4;w++)for(let b=0;b<k;b++){
       let x=0n,y=0n;
       // Original expansion of each row coefficient (matrix A G).
       for(let j=0;j<h;j++)for(let l=0;l<n;l++){
         let coefficient=0n;for(let r=0;r<nc;r++){coefficient+=A(m,r,j)*G(w,r,l);expandedProducts++}
         x+=coefficient*R(p,j,l,b);expandedProducts++;
       }
       // Factored contraction, retaining every adjoint coupling.
       for(let r=0;r<nc;r++)for(let j=0;j<h;j++){
         let coefficient=0n;for(let l=0;l<n;l++){coefficient+=G(w,r,l)*R(p,j,l,b);factoredProducts++}
         y+=A(m,r,j)*coefficient;factoredProducts++;
       }
       if(x!==y)throw Error("factor mismatch");
       term[0].push(x);term[1].push(y);comparisons++;
       total[0][pos]+=x;total[1][pos]+=y;pos++;
     }
     contributions[0].push(term[0]);contributions[1].push(term[1]);
   }
   for(let i=0;i<total[0].length;i++){
     if(total[0][i]!==total[1][i])throw Error("cross-input mismatch");
     if(contributions[0][0][i]+contributions[0][1][i]!==0n)throw Error("signed cancellation mismatch");
     if(contributions[0][0][i]!==0n)crossCancelled++;
     if(total[0][i]===0n)zero++;
     comparisons++;
   }
 }
 return {passed:true,trials,comparisons,zero_residual_entries:zero,nonzero_signed_cross_input_cancellations:crossCancelled,scope:"Deterministic integer controls only; every comparison also applies with common rational denominators, not a native F4 result."};
}
console.log(JSON.stringify(exactFactorControl(),null,2));
