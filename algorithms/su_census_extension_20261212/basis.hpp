#pragma once
#include <bits/stdc++.h>
#include <immintrin.h>
using namespace std;
using I=long long;
using S=string;
int prime=5711;
using F=short;
inline F m(I x){x%=prime;return x<0?x+prime:x;}
inline F add(int x,int y){int z=x+y;return z>=prime?z-prime:z;}
inline F mul(int x,int y){return int(x*y)%prime;}
vector<F> inverse_mod,sq;
void init_field(int p){
 prime=p;inverse_mod.assign(p,0);sq.assign(p,-1);
 for(int i=1;i<p;i++){
  int a=i,b=1,t=p-2;while(t){if(t&1)b=mul(b,a);t>>=1;a=mul(a,a);}
  assert(mul(b,i)==1);inverse_mod[i]=b;
 }
 for(int i=0;i<=(p-1)/2;i++)sq[mul(i,i)]=i;
}
inline F inv(int x){int z=m(x);assert(z);return inverse_mod[z];}
inline F axial(int d){assert(d);return inv(d);}
inline F off(int d){int a=inv(d),b=sq[m(1-a*a)];if(b<0)cerr<<"nonresidue "<<d<<"\n";assert(b>=0);return b;}
string show(S s){string t;for(unsigned char x:s)t+="0123456789abcdef"[x];return t;}
int sum(const S&s){return accumulate(s.begin(),s.end(),0);}
int get(const S&s,int i){return i<int(s.size())?s[i]:0;}
S norm(S s){while(!s.empty()&&!s.back())s.pop_back();return s;}
S conj(S s){S z;for(int i=0;i<get(s,0);i++){int t=0;for(int a:s)t+=a>i;z+=char(t);}return z;}
S plusbox(S s,int i){assert(i<=int(s.size())&&(!i||get(s,i-1)>get(s,i)));if(i==int(s.size()))s+=char(0);s[i]++;return s;}
S minusbox(S s,int i){assert(get(s,i)>get(s,i+1));s[i]--;return norm(s);}
vector<int> corners(const S&s){vector<int> r;for(int i=0;i<int(s.size());i++)if(s[i]>get(s,i+1))r.push_back(i);return r;}
vector<int> adders(const S&s,int d=15){vector<int> r;for(int i=0;i<d&&i<=int(s.size());i++)if(!i||s[i-1]>get(s,i))r.push_back(i);return r;}
vector<S> parts(int n,int cap=20){if(n==0)return {""};vector<S> r;for(int i=min(n,cap);i>0;i--)for(auto&s:parts(n-i,i))r.push_back(char(i)+s);return r;}
I dim_syt(const S&s){static map<S,I> cache;if(!s.size())return 1;auto [it,newkey]=cache.emplace(s,0);if(newkey)for(int i:corners(s))it->second+=dim_syt(minusbox(s,i));return it->second;}
struct Mat{
 int r=0,c=0;vector<F> v;
 Mat()=default;
 Mat(int r,int c):r(r),c(c),v((size_t)r*c,0){}
 static Mat id(int n){Mat t(n,n);for(int i=0;i<n;i++)t(i,i)=1;return t;}
 F* row(int i){return v.data()+i*c;}
 const F* row(int i)const{return v.data()+i*c;}
 F& operator()(int i,int j){return row(i)[j];}
 F operator()(int i,int j)const{return row(i)[j];}
 Mat trans()const{Mat t(c,r);for(int i=0;i<r;i++)for(int j=0;j<c;j++)t(j,i)=(*this)(i,j);return t;}
 Mat slice(int a,int b,int h,int w)const{assert(a>=0&&a+h<=r&&b>=0&&b+w<=c);Mat q(h,w);for(int i=0;i<h;i++)copy_n(row(i+a)+b,w,q.row(i));return q;}
 void put(int a,int b,const Mat&x,F f=1){assert(a+x.r<=r&&b+x.c<=c);for(int i=0;i<x.r;i++)for(int j=0;j<x.c;j++)if(x(i,j))(*this)(a+i,b+j)=m((*this)(a+i,b+j)+f*x(i,j));}
 void scale(F f){for(auto &x:v)x=mul(x,f);}
 bool nz()const{return any_of(v.begin(),v.end(),[](F a){return a;});}
 friend bool operator==(const Mat&a,const Mat&b){return a.r==b.r&&a.c==b.c&&a.v==b.v;}
};
Mat slow_prod(const Mat&a,const Mat&b){
 assert(a.c==b.r); Mat r(a.r,b.c);
 vector<I> t(b.c);
 for(int i=0;i<a.r;i++){
  fill(t.begin(),t.end(),0);
  for(int j=0;j<a.c;j++)if(a(i,j)){
   I f=a(i,j);for(int k=0;k<b.c;k++)t[k]+=f*b(j,k);
  }
  for(int k=0;k<b.c;k++)r(i,k)=m(t[k]);
 }
 return r;
}
vector<int> slow_ech(Mat&a){
 vector<int> p;
 for(int j=0;j<a.c&&int(p.size())<a.r;j++){
  int k=p.size(),i=k;
  while(i<a.r&&!a(i,j))i++;
  if(i==a.r)continue;
  if(i!=k)swap_ranges(a.row(k),a.row(k)+a.c,a.row(i));
  int s=inv(a(k,j));
  for(int b=j;b<a.c;b++)a(k,b)=mul(s,a(k,b));
  for(int b=0;b<a.r;b++)if(b!=k&&a(b,j)){
   s=prime-a(b,j);
   for(int t=j;t<a.c;t++)a(b,t)=mul(a(k,t),s)+a(b,t)>=prime?mul(a(k,t),s)+a(b,t)-prime:mul(a(k,t),s)+a(b,t);
  }
  p.push_back(j);
 }
 return p;
}
#include "fast.hpp"
Mat ker(Mat t){
 auto p=ech(t); Mat r(t.c,t.c-p.size());
 for(int j=0,k=0;j<t.c;j++){
  if(k<int(p.size())&&j==p[k]){k++;continue;}
  r(j,j-k)=1;
  for(int i=0;i<k;i++)r(p[i],j-k)=m(-t(i,j));
 }
 return r;
}
Mat inverse(const Mat&t){
 assert(t.r==t.c);int n=t.r;Mat x(n,2*n);
 x.put(0,0,t);x.put(0,n,Mat::id(n));
 auto p=ech(x);
 assert(n==0||p.back()==n-1);
 return x.slice(0,n,n,n);
}
using Vec=map<S,F>;
void axpy(Vec&v,const Vec&w,F c){
 for(auto &[k,a]:w){F &b=v[k];b=add(b,mul(c,a));if(!b)v.erase(k);}
}
I dot(const Vec&a,const Vec&b){
 I z=0;for(auto &[k,c]:a){auto it=b.find(k);if(it!=b.end())z+=c*it->second;}return m(z);
}
int dist(const S&start,const S&w,int k){
 int i=w[k],j=w[k+1];if(i==j)return 1;
 int d=get(start,j)-get(start,i)+i-j;
 for(int p=0;p<k;p++)d+=(w[p]==j)-(w[p]==i);
 return d;
}
Vec apply_swap(const S&start,const Vec&v,int k){
 Vec out;
 for(auto &[w,c]:v){
  int d=dist(start,w,k);auto &a=out[w];a=add(a,mul(c,axial(d)));
  if(abs(d)>1){S z=w;swap(z[k],z[k+1]);auto &b=out[z];b=add(b,mul(c,off(d)));}
 }
 for(auto i=out.begin();i!=out.end();)if(!i->second)i=out.erase(i);else++i;
 return out;
}
Vec single(const S&start,S word,int first,int sign){
 Vec out;out[word]=1;
 vector<S> q{word};
 for(size_t j=0;j<q.size();j++){
  S w=q[j];
  for(int k=first;k+1<int(w.size());k++){
   int d=dist(start,w,k);
   if(abs(d)==1){assert(d==sign);continue;}
   S v=w;swap(v[k],v[k+1]);
   int z=m((I)out[w]*(sign-axial(d))*inv(off(d)));
   if(!out.count(v)){out[v]=z;q.push_back(v);}
   else assert(out[v]==z);
  }
 }
 return out;
}
Vec tensor(const Vec&a,const Vec&b){
 Vec r;
 for(auto&[k,x]:a)for(auto&[j,y]:b)r[k+j]=mul(x,y);
 return r;
}
struct Step{
 S w;int idx;
 bool operator<(const Step&o)const{return tie(w,idx)<tie(o.w,o.idx);}
 bool operator==(const Step&o)const{return w==o.w&&idx==o.idx;}
};
struct Path{
 Step first,second;
 bool operator<(const Path&o)const{return tie(first,second)<tie(o.first,o.second);}
};
struct Local{
 vector<Path> src,dst;
 Mat op;
};
struct Split{
 vector<Path> dst;
 Mat op;
};
struct Category{
 int n; // 0 for the Taylor variables
 map<tuple<S,int,S>,vector<Vec>> transitions;
 map<tuple<S,int,int,S>,Local> twists;
 map<tuple<S,int,int,S>,Split> splits;
 map<S,Vec> units;
 Category(int n):n(n){}
 int degree(int k)const{return n?n:k;}
 S shifted(const S&w,int by)const{
  if(!n)return w;S t(n,0);for(int i=0;i<n;i++)t[i]=get(w,i)+by;return t;
 }
 S normalize(S w)const{
  if(n){w.resize(n,0);int a=w.back();for(char&x:w)x-=a;}
  return norm(w);
 }
 S inc(const S&v)const{
  return n?shifted(v,1):v;
 }
 vector<S> prev(const S&w,int k){
  vector<S> ans;
  if(n<0)return {""};
  if(n){
   S u=shifted(w,1);
   for(int i=0;i<n;i++)for(int j=0;j<n;j++){
    S z=u;z[i]--;z[j]++;
    if(!is_sorted(z.rbegin(),z.rend())||(i==j&&i))continue;
    S p=normalize(z);
    if(!edges(p,k,w).empty())ans.push_back(p);
   }
  }else{
   function<void(S,int,int)> rec=[&](S v,int i,int t){
    if(!t){ans.push_back(norm(v));return;}
    if(i==int(v.size()))return;
    for(int a=0;a<=min(t,v[i]-get(v,i+1));a++){
     S u=v;u[i]-=a;rec(u,i+1,t-a);
    }
   };rec(w,0,k);
  }
  return ans;
 }
 const vector<Vec>&edges(S w,int k,S t){
  if(n)k=1;
  auto [it,fresh]=transitions.try_emplace({w,k,t});auto&ans=it->second;if(!fresh)return ans;
  if(n<0){ans.resize(-n);return ans;}
  if(!n){
   if(sum(t)!=sum(w)+k)return ans;
   S word;for(int i=0;i<(int)t.size();i++){
    if(t[i]<get(w,i)||get(w,i)<get(t,i+1))return ans;
    word+=S(t[i]-get(w,i),char(i));
   }
   if((int)word.size()==k)ans.push_back(single(w,word,0,1));
  }else{
   w.resize(n,0);t.resize(n,0);int diff=sum(w)+n-sum(t);
   if(diff%n)return ans;
   for(auto&x:t)x+=diff/n;
   Vec u;
   bool scalar=true;for(int i=0;i<n;i++)if(t[i]!=w[i]+1)scalar=false;
   vector<Vec> ortho;
   if(scalar){
    S z;for(int i=0;i<n;i++)z+=char(i);
    ortho.push_back(single(w,z,0,-1));
   }
   for(int i:adders(w,n)){
    S v=plusbox(w,i),word(1,char(i));bool ok=true;
    for(int j=0;j<n;j++){
     if(t[j]<v[j]||t[j]>v[j]+1)ok=false;
     if(t[j]>v[j])word+=char(j);
    }
    if(!ok)continue;
    Vec x=single(w,word,1,-1);
    for(auto&y:ortho)axpy(x,y,m(-dot(y,x)*inv(dot(y,y))));
    if(!x.empty()){assert(dot(x,x));ortho.push_back(x);ans.push_back(x);}
   }
  }
  return ans;
 }
 vector<Path> pairs(const S&w,int a,int b,const S&t){
  vector<Path> r;
  for(auto&v:prev(t,b)){
   int rows=edges(w,a,v).size(),cols=edges(v,b,t).size();
   for(int i=0;i<rows;i++)for(int j=0;j<cols;j++)r.push_back({{v,i},{t,j}});
  }
  return r;
 }
 Vec prodword(const S&w,int a,int b,Path p){
  return tensor(edges(w,a,p.first.w)[p.first.idx],edges(p.first.w,b,p.second.w)[p.second.idx]);
 }
 Vec shuffle(const S&w,Vec p,int a,int b){
  for(int i=0;i<b;i++)for(int j=a-1;j>=0;j--)p=apply_swap(w,p,i+j);return p;
 }
 const Local& swap2(S w,int a,int b,S t){
  if(n)a=b=1;
  auto [it,fresh]=twists.try_emplace({w,a,b,t});auto &z=it->second;if(!fresh)return z;
  z.src=pairs(w,a,b,t);z.dst=pairs(w,b,a,t);
  assert(z.src.size()==z.dst.size());
  z.op=Mat(z.dst.size(),z.src.size());
  if(n<0){for(int q=0;q<n*n;q++)z.op((q%(-n))*(-n)+q/(-n),q)=1;return z;}
  vector<Vec> dst;
  for(auto&p:z.dst)dst.push_back(prodword(w,b,a,p));
  for(int j=0;j<(int)z.src.size();j++){
   Vec x=shuffle(w,prodword(w,a,b,z.src[j]),degree(a),degree(b));
   for(int i=0;i<(int)dst.size();i++)z.op(i,j)=m(dot(dst[i],x)*inv(dot(dst[i],dst[i])));
  }
  return z;
 }
 const Vec&unit(S w){
  auto [it,fresh]=units.try_emplace(w);auto &r=it->second;if(!fresh)return r;
  S z;for(int i=0;i<n;i++)z+=char(i);r=single(w,z,0,-1);
  if(!w.empty()){
   S p=shifted(w,1);
   int u=0,v=n-1;
   while(u<n-1&&p[u]==p[u+1])u++;
   while(v>0&&p[v]==p[v-1])v--;
   p[u]--;p[v]++;p=normalize(p);
   assert(p!=w);
   auto&ve=edges(p,1,w);assert(!ve.empty());
   Vec x=shuffle(p,tensor(unit(p),ve[0]),n,n);
   Vec y=tensor(ve[0],r);
   int factor=m(dot(y,x)*inv(dot(y,y)));
   for(auto&[k,c]:r)c=mul(c,factor);
   assert(x==tensor(ve[0],r));
  }
  return r;
 }
 const Split& split(S w,int i,int j,S t){
  if(n)i=j=1;
  auto [it,fresh]=splits.try_emplace({w,i,j,t});auto&z=it->second;if(!fresh)return z;
  auto&from=edges(w,i+j,t);z.dst=pairs(w,i,j,t);z.op=Mat(z.dst.size(),from.size());
  for(int a=0;a<(int)from.size();a++){
   Vec x=from[a];
   if(n){
    x=shuffle(w,tensor(unit(w),from[a]),n,1);
    auto y=shuffle(w,x,n,n);axpy(x,y,prime-1);
   }
   for(int b=0;b<(int)z.dst.size();b++){
    auto y=prodword(w,i,j,z.dst[b]);z.op(b,a)=m(dot(x,y)*inv(dot(y,y)));
    axpy(x,y,m(-z.op(b,a)));
   }
   assert(x.empty());
  }
  return z;
 }
};
