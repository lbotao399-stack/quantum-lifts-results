// Independent integer control of substitution into the full paired rows.
// Uses actual native ghost multiplicities and numerator ratios but artificial
// scalar coefficients. This is not a native rank computation.
const assert=require("node:assert/strict");
const ghost={"0006":[-1224n,441n],"0008":[1n],"0015":[-36n],"0024":[2916n,1467n,-10647n],"0104":[-216n],"1014":[-341355n,15645n,465885n],"1015":[-21n],"1104":[-210n,-118n],"2004":[373171750n,-245243460n,-139997060n],"2006":[-1n]};
let seed=123456789n;
function value(){seed=(1664525n*seed+1013904223n)&0xffffffffn;return seed%17n-8n}
let cfg=0,coeff=0,residual=0,cancellation=0;
for(let trial=0;trial<96;trial++){
  let selected=["0006","0008","0015","0024","0104","1014","1015","1104","2004","2006"].filter((x,i)=>(i+trial)%3!==0);
  let c=1+trial%4,n=2+trial%7;
  let ks=selected.map((x,i)=>{let d=1+(i+trial)%7,s=1+(i+2*trial)%5,g=ghost[x].length;return {d,s,g,v:Array.from({length:d*c},()=>Array.from({length:s},value)),a:Array.from({length:n},()=>Array.from({length:d},value)),G:ghost[x],z:Array.from({length:s},()=>Array.from({length:g},value))}});
  for(let t=0;t<c;t++)for(let i=0;i<n;i++){
    let direct=0n,assembled=0n;
    for(let k of ks){
      let via=0n;
      for(let h=0;h<k.d;h++)for(let j=0;j<k.g;j++){
        let raw=0n;for(let s=0;s<k.s;s++)raw+=k.v[h*c+t][s]*k.z[s][j];
        direct+=k.a[i][h]*k.G[j]*raw;
      }
      for(let s=0;s<k.s;s++)for(let j=0;j<k.g;j++){
        let col=0n;for(let h=0;h<k.d;h++)col+=k.a[i][h]*k.G[j]*k.v[h*c+t][s];
        let alt=k.G[j]*k.a[i].reduce((v,x,h)=>v+x*k.v[h*c+t][s],0n);
        assert.equal(col,alt);
        coeff++;via+=col*k.z[s][j];
      }
      if(via&&assembled&&((via>0n)!==(assembled>0n)))cancellation++;
      assembled+=via;
    }
    assert.equal(direct,assembled);
    residual++;
  }cfg++;
}
const result={configurations:cfg,exact_coefficient_checks:coeff,exact_full_residual_checks:residual,signed_cross_input_cancellations:cancellation};
console.log(JSON.stringify(result));
