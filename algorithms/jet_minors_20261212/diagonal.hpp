#pragma once
#include "sector.hpp"
int ordered(Word &w,int n){
 int s=1;
 for(int i=1;i<n;i++){
    int j=i,x=w[i];
    while(j&&w[j-1]>x){s*=signof(odd(x)*odd(w[j-1]));w[j]=w[j-1];j--;}
    if(j&&w[j-1]==x&&odd(x))return 0;
    w[j]=x;
 }
 return s;
}
template<class F> void diagonal(const Word &w,F&&out){
 Word x;int n=w.len();
 auto rec=[&](auto&&rec,int i,int s)->void{
   if(i==n){auto z=x;int a=ordered(z,n);if(a)out(z,s*a);return;}
   int j=i;while(!(w[j++]&128)){}
   if(sympl&&(j-i)%2)return;
   for(int k=i;k<j;k++)if(odd(w[k]))for(int h=i;h<k;h++)if((w[k]&127)==(w[h]&127))return;
   int l=j-i;
   if(sympl){
     for(int z=0;z<3;z++){
      for(int k=i;k<j;k++){assert((w[k]&127)<64);x[k]=(w[k]&127)+64*z;}
      rec(rec,j,2*s);
     }
   }else{
     for(int z=0;z<(1<<l);z++){
       int c=signof(l)+(!z||z==(1<<l)-1);if(!c)continue;
       for(int k=i;k<j;k++)x[k]=(w[k]&127)+128*((z>>(k-i))&1);
       rec(rec,j,c*s);
     }
   }
 };
 rec(rec,0,1);
}
using Poly=map<uint64_t,num>;
struct Diagonal{
 vector<Row> vectors;
 vector<int> product;
 vector<Word> keys,parents;
 vector<int> piv,ind,free;
 int n;
 int index(Word w){auto [it,fresh]=ids.emplace(w,keys.size());if(fresh)keys.push_back(w);return it->second;}
 Table ids;
 vector<Row> lift;
 vector<int> cover;
 void make(Sector&s,const vector<Poly>&extra={}){
   vector<Row> raw;set<Word> raised;
   for(auto w:s.finite){
     Row r;diagonal(w,[&](Word x,int k){r.emplace_back(index(x),k);});
     raw.push_back(move(r));
   }
   for(auto&poly:extra){
      Row r;
      for(auto [z,k]:poly)if(k){
        Word x;
        for(int j=0;j<7;j++){x[j]=(z>>(8*j))&255;}
        r.emplace_back(index(x),red(k));
      }
      raw.push_back(move(r));
   }
   int y=s.c.y;
   for(int cur=0;cur<(int)keys.size();cur++)for(int i=0;i<y;i++)if(bof(keys[cur][i])){auto w=keys[cur];
      auto x=w;x[i]+=14;
      if(ordered(x,y)&&raised.insert(x).second){
        for(int j=0;j<y;j++)if((x[j]&(sympl?63:127))>=16){
          Word z=x;z[j]-=14;if(ordered(z,y))index(z);
        }
      }
   }
   Span a(keys.size());Dense d(keys.size());
   for(auto &w:raised){
     for(int i=0;i<y;i++)if((w[i]&(sympl?63:127))>=16){
        Word u=w;u[i]-=14;int t=ordered(u,y);
        if(t){
          auto it=ids.find(u);
          if(it!=ids.end())d.add(it->second,t*(1+bof(w[i])));
        }
     }
     int z=a.push(d.take());if(z>=0){parents.push_back(w);piv.push_back(z);}
   }
   assert(raised.size()==size_t(a.rank));auto q=a.quotient();free=a.free_cols();Span g(free.size());
   for(auto &r:raw){
      for(auto [j,b]:r)d.add(q[j],b);
      auto x=d.take();
      g.push(x,vectors.size());vectors.push_back(move(x));
   }
   n=g.rank;cover=g.lead;ind=g.witness;
   vector<int> newi(free.size(),-1);for(int i=0;i<n;i++)newi[cover[i]]=i;
   lift.resize(q.size());
   for(int i=0;i<int(q.size());i++)for(auto [j,b]:q[i])if(newi[j]>=0)lift[i].emplace_back(newi[j],b);
   for(auto&r:vectors){
     Row v;for(auto [j,b]:r)if(newi[j]>=0)v.emplace_back(newi[j],b);r.swap(v);
   }
 }
};
