// Native divided jets on the single-theta face of the full relative complex.
#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>
using namespace std;
using num = long long;
using byte1 = unsigned char;
using Clock=std::chrono::steady_clock;
long long now(){return std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now().time_since_epoch()).count();}
int signof(int n){return 1-2*(n&1);}
bool sympl=false;
int prime=65521;
int red(num v){int x=v%prime;return x<0?x+prime:x;}
int inv(int x){assert(x>0&&x<prime);int y=1;for(int j=prime-2;j;j>>=1,x=red(num(x)*x))if(j&1)y=red(num(y)*x);return y;}
using Row=vector<pair<int,int>>;
struct Dense {
 vector<num> v;
 vector<int> keys;
 vector<byte1> seen;
 Dense(int d=0):v(d),seen(d){}
 void add(int i,num x){if(!seen[i]){keys.push_back(i);seen[i]=true;}v[i]+=x;}
 void add(const Row&r,num x=1){for(auto [i,a]:r)add(i,x*a);}
 Row take(){
  Row r;r.reserve(keys.size());
  for(int i:keys){int x=red(v[i]);if(x)r.push_back({i,x});v[i]=0;seen[i]=false;}
  keys.clear();sort(r.begin(),r.end());return r;
 }
};
struct Span {
 int n,rank=0,det=1;
 vector<Row> rows;
 vector<int> used;
 vector<num> v;
 vector<unsigned long long> words;
 int top=-1;
 vector<int> label;
 vector<int> witness;
 vector<int> lead;
 explicit Span(int size):n(size),rows(n),v(n),words((n+63)/64),label(n,-1){}
 void add(int i,num x){
   words[i>>6]|=1ULL<<(i&63);top=max(top,i>>6);v[i]+=x;
 }
 int next(){
   while(top>=0&&!words[top])--top;
   if(top<0)return -1;
   int p=63-__builtin_clzll(words[top]);words[top]^=1ULL<<p;
   return top*64+p;
 }
 int push(const Row&r,int tag=-1,Row *residual=nullptr){
   for(auto [i,x]:r)if(x)add(i,x);int pivot=-1;
   while(top>=0){
    int j=next();if(j<0)break;
    int x=red(v[j]);v[j]=0;if(!x)continue;
    if(rows[j].empty()){
      if(residual){residual->push_back({j,x});continue;}
      auto&w=rows[j];w.push_back({j,1});int b=inv(x);
      for(int i=next();i>=0;i=next()){int y=red(v[i]);v[i]=0;if(y)w.push_back({i,red(num(b)*y)});}
      pivot=j;det=red(num(x)*det);rank++;label[j]=tag;witness.push_back(tag);lead.push_back(j);break;
    }
    auto &w=rows[j];num c=prime-x;
    for(size_t z=1;z<w.size();++z){
      auto [k,a]=w[z];words[k>>6]|=1ULL<<(k&63);v[k]+=c*a;
    }
   }
   return pivot;
 }
 Row reduce(const Row&r){Row u;push(r,-1,&u);return u;}
 vector<int> free_cols()const{vector<int> t;for(int i=0;i<n;i++)if(rows[i].empty())t.push_back(i);return t;}
 vector<Row> quotient()const{
    vector<Row> out(n);int idx=0;Dense z(n-rank);
    for(int i=0;i<n;i++)if(rows[i].empty()){out[i].push_back({idx++,1});}
    else{for(auto [j,c]:rows[i])if(j!=i)z.add(out[j],prime-c);out[i]=z.take();}
    return out;
 }
};
struct Charge{
 int a=0,b=0,t=0,y=0;
 bool ok()const{return a>=0&&b>=0&&t>=0&&y>=0&&y<=a+b+t&&(y>0||a+b+t==0)&&t<=y;}
 int d()const{return a+b+t;}
 Charge operator+(const Charge&r)const{return {a+r.a,b+r.b,t+r.t,y+r.y};}
 Charge operator-(const Charge&r)const{return {a-r.a,b-r.b,t-r.t,y-r.y};}
 bool operator<(const Charge&r)const{return tie(a,b,t,y)<tie(r.a,r.b,r.t,r.y);}
};
int aof(int x){return (x>>4)&7;}
int bof(int x){return (x>>1)&7;}
int tof(int x){return x&1;}
int odd(int x){return 1-tof(x);}
int letter(int a,int b,int t){return a*16+b*2+t;}
Charge weight(int x){return {aof(x),bof(x),tof(x),1};}
// 7 low bits hold a letter, top bit marks an end of trace.
struct Word{
 array<byte1,12> w{};
 byte1&operator[](int i){return w[i];}
 byte1 operator[](int i)const{return w[i];}
 bool operator==(const Word&v)const{return w==v.w;}
 bool operator<(const Word&v)const{return memcmp(w.data(),v.w.data(),12)<0;}
 int len()const{int n=0;while(n<12&&w[n])n++;return n;}
 int ferm()const{int m=0;for(int i=0;i<12&&w[i];i++)m+=odd(w[i]);return m;}
 Charge charge()const{Charge v;for(int i=0;i<12&&w[i];i++)v=v+weight(w[i]);return v;}
};
struct HashWord{
 size_t operator()(const Word&x)const{uint64_t l;uint32_t h;memcpy(&l,x.w.data(),8);memcpy(&h,x.w.data()+8,4);l=(l^h*0x9e3779b97f4a7c15ULL)*0x9e3779b97f4a7c15ULL;return l^(l>>29);}
};
string encode(const Word&w){
  static const char hex[]="0123456789abcdef";string r;
  for(int i=0;i<w.len();i++){r+=hex[w[i]>>4];r+=hex[w[i]&15];}return r;
}
// Primitive cyclic orientation and, in the symplectic case, reversal on each trace.
int rotate_canonical(byte1*f,int n,bool both=false,bool negative=false){
 if(n<2)return 0;
 int count=0;for(int i=0;i<n;i++)count+=odd(f[i]);
 byte1 m[12];memcpy(m,f,n);int s=1;
 for(int r=0;r<=int(both);r++){
    int a=0,b=r*(n+count*(count-1)/2+int(negative));
    for(int j=0;j<n;j++){
      int phase=signof(b+a*(count-a));
      int l=0;
      for(;l<n;l++){
        int k=j+l;if(k>=n)k-=n;if(r)k=n-1-k;
        if(f[k]<m[l]){
          for(int u=l;u<n;u++){int p=j+u;if(p>=n)p-=n;if(r)p=n-1-p;m[u]=f[p];}
          s=phase;break;
        }
        if(f[k]>m[l])break;
      }
      if(l==n&&phase!=s)return 0;
      a+=odd(f[r?n-j-1:j]);
    }
 }
 memcpy(f,m,n);return s;
}
int order_traces(Word&w,int n,bool cyclic){
 int count=0,s=1;
 struct Part{int i,n,f;};Part parts[6];int i=0;
 while(i<n){int j=i,f=0;do{f+=odd(w[j]);j++;}while(!(w[j-1]&128));
   if(j==i+1)return 0;
   if(cyclic){w[j-1]&=127;s*=rotate_canonical(&w[i],j-i,sympl);if(!s)return 0;w[j-1]|=128;}
   int l=count++;
   for(;l>0;l--){
      auto p=parts[l-1];int d=memcmp(&w[p.i],&w[i],min(p.n,j-i));
      if(!d&&(f&1))return 0;if(d<=0)break;
      parts[l]=p;s*=signof(p.f*f);
   }
   parts[l]={i,j-i,f};i=j;
 }
 Word x;int t=0;
 for(int j=0;j<count;j++){auto p=parts[j];memcpy(&x[t],&w[p.i],p.n);t+=p.n;}
 w=x;return s;
}
int transpose(Word&w,int n){
 int i=0,s=1;
 while(i<n){int j=i,f=0;do{f+=odd(w[j]);j++;}while(!(w[j-1]&128));w[j-1]&=127;
  for(int l=i,h=j-1;l<h;l++,h--)swap(w[l],w[h]);s*=signof(j-i+f*(f-1)/2)*rotate_canonical(&w[i],j-i);if(!s)return 0;
  w[j-1]|=128;i=j;
 }
 return s*order_traces(w,n,false);
}
int canon(Word&w,int n,int parity){
 bool single=true;
 for(int i=0;i<n-1;i++)single&=w[i]<128;
 if(single){
   w[n-1]&=127;
   int t=rotate_canonical(w.w.data(),n,sympl||parity,!sympl&&parity<0);
   w[n-1]|=128;
   return t;
 }
 int s=order_traces(w,n,true);if(!s||sympl||!parity)return s;
 Word rev=w;int t=transpose(rev,n)*parity;
 if(w==rev&&t<0)return 0;
 if(rev<w){s*=t;w=rev;}return s;
}
struct Trace{
 Word x;
 Charge c;
 bool isodd;
 bool operator<(const Trace&r)const{return x<r.x;}
};
template<class F>void letters(Charge c,int l,Word x,int j,F&&f,bool cyclic=false){
 if(j==l){f(x);return;}
 if(l-j==1&&c.y==1){int h=letter(c.a,c.b,c.t);if(j&&cyclic&&h<x[0])return;x[j]=h;f(x);return;}
 int maxd=c.a+c.b+c.t-c.y+1;
 for(int a=cyclic&&j?aof(x[0]):0;a<=min(c.a,maxd);a++)
 for(int b=0;b<=min(c.b,maxd-a);b++)
 for(int t=(c.t==c.y);t<=min(1,c.t);t++){
  if(!a&&!b&&!t)continue;
  Charge q=c-Charge{a,b,t,1};if(!q.ok())continue;
  x[j]=letter(a,b,t);if(cyclic&&x[j]<x[0])continue;letters(q,l,x,j+1,f,cyclic);
 }
}
vector<Trace> traces(Charge c,int maxlen,bool open){
 vector<Trace> r;
 for(int l=(open&&!sympl?1:2);l<=maxlen;l++)if(open||l!=c.y-1)
 letters(c,l,{},0,[&](Word x){
   if(!open){
     Word y=x;if(!rotate_canonical(y.w.data(),l,sympl)||!(y==x))return;
     assert(l>=2);x[l-1]|=128;
   }else if(sympl){
     Word y=x;reverse(y.w.begin(),y.w.begin()+l);int f=x.ferm();
     if(y<x||(x==y&&signof(l+f*(f-1)/2)<0))return;
   }
   r.push_back({x,x.charge(),bool(x.ferm()&1)});
 },!open);
 sort(r.begin(),r.end());return r;
}
template<class F>void multis(const vector<Trace>&t,Charge c,int start,Word x,int pos,F&&fn,map<Charge,vector<int>>&cache){
 if(!c.y){fn(x);return;}
 auto [ix,fresh]=cache.emplace(c,vector<int>());auto&z=ix->second;
 if(fresh)for(int j=0;j<(int)t.size();j++){auto q=c-t[j].c;if(q.ok()&&q.y!=1)z.push_back(j);}
 for(auto it=lower_bound(z.begin(),z.end(),start);it!=z.end();++it){int j=*it;
   const auto&u=t[j];auto q=c-u.c;if(!q.ok()||q.y==1)continue;
   Word y=x;memcpy(&y[pos],u.x.w.data(),u.c.y);multis(t,q,j+u.isodd,y,pos+u.c.y,fn,cache);
 }
}
vector<Word> enumerate(Charge c,int parity){
 vector<Word> words;if(!c.ok())return words;
 if(c.y>=2){
   letters(c,c.y,{},0,[&](const Word&x){
      Word u=x;if(!rotate_canonical(u.w.data(),c.y,sympl||parity,!sympl&&parity<0)||!(u==x))return;
      u[c.y-1]|=128;

      words.push_back(u);
   },true);
 }
 auto t=traces(c,c.y-2,false);
 map<Charge,vector<int>> cache;multis(t,c,0,{},0,[&](const Word&x){
  if(!sympl&&parity){auto y=x;int s=transpose(y,c.y);if(y<x||(x==y&&s!=parity))return;}
  words.push_back(x);
 },cache);
 sort(words.begin(),words.end());
 return words;
}
template<class F>void ladder(Word w,int n,int parity,bool up,F&&f){
 for(int i=0;i<n;i++)if(up?bof(w[i]):aof(w[i])){
   Word y=w;y[i]+=up?14:-14;int s=canon(y,n,parity);
   if(s)f(y,s*(1+(up?aof(w[i]):bof(w[i]))));
 }
}
template<class F>void variation(Word w,int n,int parity,F&&fn){
 int phase=1;
 for(int i=0;i<n;i++){
   int old=w[i];
   for(int a=0;a<=aof(old);a++)for(int b=0;b<=bof(old);b++)for(int t=0;t<=tof(old);t++){
    int x=letter(a,b,t),y=old-x;if(!x||!(y&127))continue;
    Word u=w;for(int j=n;j>i;j--)u[j]=w[j-1];u[i]=x;u[i+1]=y;
    int sign=canon(u,n+1,parity);
    if(sign)fn(u,phase*sign*signof(tof(old)+odd(x)*tof(y)));
   }
   phase*=signof(odd(old));
 }
}
