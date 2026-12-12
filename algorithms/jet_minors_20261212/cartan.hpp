// Complete single-theta Cartan image over Q. This header does not use the native finite-field reducer.
#pragma once
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <map>
#include <numeric>
#include <unordered_map>
#include <utility>
#include <vector>
namespace cartan {
using namespace std;
using I=long long;
using U=uint64_t;
using V=vector<pair<U,I>>;
using P=map<U,I>;
using W=unordered_map<U,I>;
using G=array<int,6>; // degree, hp, hm, sp, sm, mask
using R=vector<G>;
inline I checked(__int128 v){
 if(v <= numeric_limits<I>::min() || v > numeric_limits<I>::max())abort();
 return I(v);
}
inline void inc(I& a,I b,I c=1){a=checked(a+__int128(b)*c);}
inline V compact(const W& w){
 V r;r.reserve(w.size());for(auto x:w)if(x.second)r.push_back(x);
 sort(r.begin(),r.end());return r;
}
inline void primitive(V& a){
 I d=0;for(auto&x:a){d=gcd(d,x.second);if(d==1)return;}
 if(d)for(auto&x:a)x.second/=d;
}
// Independent sparse fraction-free echelon. No numerical threshold or modular upper bound.
struct Basis {
 unordered_map<U,V> piv;
 bool add(V a){
  V b;primitive(a);
  while(!a.empty()){
   auto it=piv.find(a[0].first);
   if(it==piv.end()){U k=a[0].first;piv.emplace(k,move(a));return true;}
   const V& c=it->second;
   I u=c[0].second,v=a[0].second,h=gcd(u,v);u/=h;v/=h;
   b.clear();b.reserve(a.size()+c.size());
   size_t i=1,j=1;
   while(i<a.size()||j<c.size()){
    U k=min(i<a.size()?a[i].first:~U(0),j<c.size()?c[j].first:~U(0));
    __int128 t=0;
    if(i<a.size()&&a[i].first==k)t=__int128(a[i++].second)*u;
    if(j<c.size()&&c[j].first==k)t-=__int128(c[j++].second)*v;
    if(t)b.emplace_back(k,checked(t));
   }
   a.swap(b);primitive(a);
  }
  return false;
 }
};
inline int odd(const G& g){return (g[1]+g[2]+g[5])&1;}
inline vector<R> recipes(int n,int f,int p,int m){
 vector<R> out;R gs,r;
 for(int d=2;d<=3;d++)for(int a=0;a<=1;a++)for(int b=0;b<=1;b++)
 for(int x=0;x<=p-a;x++)for(int y=0;y<=m-b;y++)for(int t=0;t<=1;t++)
 if(d-a-b+t<=f&&(!t||a+b))gs.push_back({d,a,b,x,y,t});
 auto rec=[&](auto&&self,int l,int f,int p,int m,size_t pos)->void{
  if(l==0){if(!(f||p||m))out.push_back(r);return;}
  if(l<2||p+m+f<l)return;
  for(size_t i=pos;i<gs.size();i++){
   auto [d,a,b,x,y,t]=gs[i];if(d>l)break;
   if(d-a-b+t>f||x+a>p||y+b>m)continue;
   r.push_back(gs[i]);self(self,l-d,f-d+a+b-t,p-x-a,m-y-b,i+odd(gs[i]));r.pop_back();
  }
 };
 rec(rec,n,f,p,m,0);return out;
}
// Sorted insertion under the Koszul rule. Every jet has a nonzero packed byte.
inline U insert_letter(U w,int a,I& c){
 U low=0;int s=0;
 while(w&&int(w&255)<a){low|=(w&255)<<s;s+=8;w>>=8;}
 if(!(a&1)){
  if(int(w&255)==a){c=0;return 0;}
  for(U h=w;h;h>>=8)if(!(h&1))c=-c;
 }
 return low|((U(a)|(w<<8))<<s);
}
inline const V& factor(const G& g,bool fourier){
 static map<pair<G,bool>,V> cache;
 auto [it,fresh]=cache.try_emplace({g,fourier});if(!fresh)return it->second;
 W w;
 auto [d,a,b,x,y,t]=g;
 int slots[3]={1,1,1};
 if(a)slots[d-a-b]=16;
 if(b)slots[d-1]=2;
 auto dist=[&](auto&&self,int j,int p,int m,I c)->void{
  if(j==d){
   for(int z=0;z<1<<d;z++){
    int count=__builtin_popcount(unsigned(z));
    int mult=fourier?(2*count-d)%3==0:((count==0||count==d)+(d==2?1:-1));
    if(!mult)continue;
    U mon=0;I coef=checked(__int128(c)*mult);
    for(int k=0;k<d&&coef;k++)mon=insert_letter(mon,slots[k]+128*(z>>k&1),coef);
    if(coef)inc(w[mon],coef);
   }
   return;
  }
  int l=slots[j];
  for(int h=j+1==d?p:0;h<=p;h++)for(int k=j+1==d?m:0;k<=m;k++){
   slots[j]=l+h*16+k*2;
   self(self,j+1,p-h,m-k,checked(__int128(c)*(l>=16?h+1:1)*((l&14)?k+1:1)));
  }
  slots[j]=l;
 };
 I c=1;for(int j=2;j<=x;j++)c*=j;for(int j=2;j<=y;j++)c*=j;
 if(!t)dist(dist,0,x,y,c);
 else for(int k=d-a-b;k<d;k++){slots[k]++;dist(dist,0,x,y,c);c=-c;slots[k]--;}
 return it->second=compact(w);
}
inline V product(const R& r,bool fourier){
 V v={{0,1}};
 for(auto& g:r){
  auto& f=factor(g,fourier);W w;
  for(auto [x,c]:v)for(auto [y,b]:f){
   I s=checked(__int128(c)*b);U z=x;
   for(U a=y;a&&s;a>>=8)z=insert_letter(z,a&255,s);
   if(s)inc(w[z],s);
  }
  v=compact(w);if(v.empty())break;
 }
 return v;
}
inline int weight(int n,int f,int p,int m){
 if(n<2||p<0||m<0||f<0||f>n||n>p+m+f)return 0;
 if(p>7||m>7||n>7)abort();
 static map<array<int,4>,int> cache;
 auto [it,fresh]=cache.try_emplace({n,f,p,m},0);if(!fresh)return it->second;
 Basis a;vector<V> vec;
 for(auto& r:recipes(n,f,p,m))vec.push_back(product(r,true));
 sort(vec.begin(),vec.end(),[](auto& x,auto& y){return x.size()<y.size();});
 for(auto& row:vec)a.add(move(row));
 return it->second=a.piv.size();
}
// Append independent tags to raised rows to recover each integral kernel relation.
inline vector<P> singlets(){
 const auto rr=recipes(7,3,4,4);map<R,U> keys;
 Basis raised,span;vector<P> out;
 constexpr U offset=U(1)<<48;
 for(size_t i=0;i<rr.size();i++){
  W w;w[offset+i]=1;
  for(size_t j=0;j<rr[i].size();j++)for(int k=0;k<2;k++){
   R r=rr[i];G&g=r[j];I c=1;
   if(k==0){if(!g[2]||g[1])continue;g[1]++;g[2]--;}
   else {if(!g[4])continue;c=g[4];g[3]++;g[4]--;}
   for(size_t l=0;l<r.size();l++)for(size_t h=0;h<l;h++)if(odd(r[l])&&odd(r[h])){
    if(r[l]==r[h])c=0;
    if(r[l]<r[h])c=-c;
   }
   if(c){sort(r.begin(),r.end());inc(w[keys.emplace(r,keys.size()).first->second],c);}
  }
  if(!raised.add(compact(w)))abort();
 }
 auto realize=[&](const V& rel,bool q){
  W w;
  for(auto [j,c]:rel)for(auto [b,d]:product(rr.at(j-offset),q))inc(w[b],c,d);
  V a=compact(w);primitive(a);return a;
 };
 vector<U> ids;
 for(auto& x:raised.piv)if(x.first>=offset)ids.push_back(x.first);
 sort(ids.begin(),ids.end());
 for(U index:ids){
  const auto& rel=raised.piv.at(index);
  if(!span.add(realize(rel,true)))continue;
  V v=realize(rel,false);out.emplace_back(v.begin(),v.end());
 }
 if(int(out.size())!=weight(7,3,4,4)-weight(7,3,5,3))abort();
 return out;
}
} // namespace cartan
