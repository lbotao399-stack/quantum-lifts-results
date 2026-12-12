#pragma once
#include "algebra.hpp"
using Partition=vector<int>;
using Wide=__int128_t;
num fac(int x){num r=1;for(int a=2;a<=x;a++)r*=a;return r;}
map<pair<int,int>,vector<Partition>> allparts;
const vector<Partition>& partitions(int n,int maxrow=100){
 auto [it,fresh]=allparts.emplace(make_pair(n,maxrow),vector<Partition>{});auto&v=it->second;
 if(!fresh)return v;
 if(!n)v.push_back({});
 for(int k=min(n,maxrow);k>0;k--)
  for(auto t:partitions(n-k,k)){t.insert(t.begin(),k);v.push_back(move(t));}
 return v;
}
using Shape=array<int,6>;
map<pair<Shape,Partition>,num> ctable;
num chi(Shape h,Partition c){
 if(c.empty())return 1;
 auto [it,fresh]=ctable.emplace(make_pair(h,c),0);if(!fresh)return it->second;
 int k=c.back();c.pop_back();
 for(int i=0;i<6;i++)if(h[i]>0){
   Shape a=h;int j=i;a[i]-=k;
   while(j<5&&a[j]<a[j+1]-1){swap(a[j],a[j+1]);a[j]--;a[j+1]++;j++;}
   if(a[j]<0||(j<5&&a[j]<a[j+1]))continue;
   it->second+=signof(i-j)*chi(a,c);
 }
 return it->second;
}
map<Partition,pair<num,num>> colourtab;
pair<num,num> colour(Partition cycles){
 auto [it,fresh]=colourtab.emplace(cycles,pair<num,num>{});
 if(!fresh)return it->second;
 int n=accumulate(cycles.begin(),cycles.end(),0);
 Wide da=0,db=0;
 for(int k=0;k<(1<<cycles.size());k++){
  Partition u,v;
  for(int j=0;j<(int)cycles.size();j++){
   int c=cycles[j];
   if(sympl){if(k>>j&1)u.push_back(c*2);else{u.push_back(c);u.push_back(c);}}
   else if(k>>j&1){u.push_back(c);if(c%2)v.push_back(c);else{v.push_back(c/2);v.push_back(c/2);}}
  }
  sort(u.begin(),u.end());sort(v.begin(),v.end());
  for(const auto&p:partitions(sympl?n:accumulate(u.begin(),u.end(),0))){
   if(p.size()>3)continue;Shape h{};
   for(int j=0;j<(int)p.size();j++)if(sympl)h[2*j]=h[2*j+1]=p[j];else h[j]=p[j];
   auto x=chi(h,u);
   if(sympl)da+=x;
   else{int s=signof(cycles.size()-__builtin_popcount(k));da+=s*x*x;db+=s*signof(n)*chi(h,v);}
  }
 }
 if(sympl){assert(!(da%(1<<cycles.size())));da>>=cycles.size();}
 assert(da>-(Wide(1)<<62)&&da< (Wide(1)<<62)&&abs((num)db)<(1LL<<62));
 return it->second={num(da),num(db)};
}
map<Partition,pair<num,num>> contenttab;
pair<num,num> multiplicity(Partition counts){
 sort(counts.begin(),counts.end());
 auto [it,fresh]=contenttab.emplace(counts,pair<num,num>{});if(!fresh)return it->second;
 map<Partition,num> a={{{},1}};num den=1;
 for(int k:counts){
   den*=fac(abs(k));map<Partition,num> z;
   for(auto&t:partitions(abs(k))){
     num w=fac(abs(k));int j=0,prev=0;
     for(int v:t){j=v==prev?j+1:1;prev=v;assert(!(w%(v*j)));w/=v*j;}
     if(k<0)w*=signof(k-(int)t.size());
     for(auto&[p,m]:a){
        auto v=p;v.insert(v.end(),t.begin(),t.end());sort(v.begin(),v.end());z[v]+=w*m;
     }
   }
   a.swap(z);
 }
 Wide u=0,v=0;
 for(auto&[cy,w]:a)if(w){auto [ca,cb]=colour(cy);u+=Wide(w)*ca;v+=Wide(w)*cb;}
 assert(u%den==0&&v%den==0);
 return it->second={num(u/den),num(v/den)};
}
using Skeleton=__uint128_t;
Skeleton skeleton(const Word&w){
 Skeleton t=0;
 for(int i=0;i<12&&w[i];i++)t+=Skeleton(1)<<(4*(2*(aof(w[i])+bof(w[i]))+tof(w[i])));
 return t;
}
template<class F>void contents(Charge c,int lower,Word w,int d,F &&f){
 if(!c.y){f(w);return;}
 for(int x=0;x<=c.a;x++)for(int y=0;y<=c.b;y++)for(int t=0;t<=min(c.t,1);t++){
   int a=letter(x,y,t);if(a<lower)continue;
   auto q=c-weight(a);if(!q.ok())continue;
   w[d]=a;contents(q,a,w,d+1,f);
 }
}
map<Skeleton,int> dimensions(Charge c,int parity){
 map<Skeleton,int> d;
 for(int e:{0,1}){
   Charge z=c+Charge{e,-e,0,0};if(!z.ok())continue;
   contents(z,1,{},0,[&](Word w){
      Partition counts;
      for(int i=0;i<c.y;){
        int j=i+1;while(j<c.y&&w[j]==w[i])j++;
        counts.push_back(signof(odd(w[i]))*(j-i));i=j;
      }
      auto [a,b]=multiplicity(counts);
      assert(sympl||((a+parity*b)%2==0));d[skeleton(w)]+=signof(e)*(sympl?a:((a+parity*b)/2));
   });
 }
 for(auto [s,x]:d)assert(x>=0);
 return d;
}
