// Exact finite trace ideals close to the first symplectic relation.
// Polarizations on four ordinary scalar labels. Letter bitsets are exterior jets.
#include <bits/stdc++.h>
using namespace std;
using ll=long long;
using w=string;
using M=vector<w>;
using C=array<int,4>;
using data_row=map<int,ll>;
int sg(int k){return (k&1)?-1:1;}
ll ck(__int128 x){if(x>LLONG_MAX||x<-LLONG_MAX)abort();return ll(x);}
template<class K>void inc(map<K,ll>& a,const K& x,ll v){
 if(!v)return;ll&y=a[x];y=ck(__int128(y)+v);if(!y)a.erase(x);
}
int pc(int x){return __builtin_popcount(unsigned(x));}
int f(int x){return 1-(pc(x)&1);}
int odds(const w&t){int h=0;for(int i:t)h+=f(i);return h;}
int revsign(const w&t){int m=odds(t);return sg(t.size()+m*(m-1)/2);}
int normal(w&t,bool closed){
 int k=odds(t),s=1;w a=t,b=t;reverse(b.begin(),b.end());
 auto look=[&](const w&v,int q){
  if(v<t)t=v,s=q;else if(v==t&&q!=s)s=0;
 };
 if(closed){
  for(int r=0;r<2;r++){
   const w&v=r?b:a;int e=r?revsign(v):1;
   for(size_t j=0;j<v.size();j++){
    if(v[j]<=t[0])look(j?v.substr(j)+v.substr(0,j):v,e);
    if(f(v[j]))e*=sg(k-1);
   }
  }
 }else look(b,revsign(b));
 return s;
}
int order(M&v,int skip=0){
 int c=1;
 for(int i=skip;i<int(v.size());i++){
  int j=i;
  while(j>skip&&v[j-1]>v[j]){
   if(odds(v[j-1])&odds(v[j])&1)c=-c;
   swap(v[j-1],v[j]);j--;
  }
  if(j>skip&&v[j]==v[j-1]&&(odds(v[j])&1))return 0;
 }
 return c;
}
string show(const M&v){
 string h;for(auto&t:v){h+='.';for(int a:t)h+="0123456789abcdef"[a];}return h;
}
struct Path{
 w text;C charged;int length,degree,odd;
};
vector<M> domain(C c,int l,int rank){
 int d=rank+1,e=l-2*d;
 if(e<0)return {};
 vector<Path> pool;w t;
 auto make=[&](auto&&self,int left,int rest,C a)->void{
  if(t.size()>=2){auto v=t;if(normal(v,false)==1&&v==t)pool.push_back({t,a,(int)t.size(),left-rest,odds(t)&1});}
  if(int(t.size())==e+2)return;
  for(int i=1;i<16;i++){
   if(pc(i)>rest+1)continue;
   bool ok=true;C b=a;
   for(int j=0;j<4;j++)if((i>>j)&1)if(++b[j]>c[j])ok=false;
   if(ok){t+=char(i);self(self,left,rest-pc(i)+1,b);t.pop_back();}
  }
 };
 int h=accumulate(c.begin(),c.end(),0)-l;
 make(make,h,h,{});
 sort(pool.begin(),pool.end(),[](auto&a,auto&b){return a.text<b.text;});
 vector<M> out;M u;
 auto rec=[&](auto&&self,C a,int m,int x,int rest,int pos)->void{
  if(!m){if(x==0&&rest==0)out.push_back(u);return;}
  for(int i=pos;i<int(pool.size());i++){
   auto& v=pool[i];if(v.degree>rest||v.length>x+2)continue;
   auto b=a;bool ok=true;
   for(int j=0;j<4;j++)if((b[j]-=v.charged[j])<0)ok=false;
   if(ok){u.push_back(v.text);self(self,b,m-1,x+2-v.length,rest-v.degree,i+v.odd);u.pop_back();}
  }
 };
 u.emplace_back("");rec(rec,c,d,e,h,0);
 if(e==2)for(auto&v:pool)if(v.length==2){
  auto a=c;for(int j=0;j<4;j++)a[j]-=v.charged[j];
  u[0]=v.text;rec(rec,a,d,0,h-v.degree,0);
 }
 return out;
}
void prim(data_row&a){
 ll z=0;for(auto [i,v]:a){z=gcd(z,v);if(z==1)return;}
 if(z>1)for(auto&[i,v]:a)v/=z;
}
void eliminate(data_row&v,const data_row&r){
 ll x=r.begin()->second,y=v.begin()->second,d=gcd(x,y);x/=d;y/=d;
 if(x!=1)for(auto&[i,b]:v)b=ck(__int128(x)*b);
 for(auto [i,b]:r)inc(v,i,ck(-__int128(y)*b));prim(v);
}
constexpr int big=100000000;
vector<data_row> high(const vector<M>&u){
 map<pair<int,M>,int> ids;
 unordered_map<int,data_row> piv;
 vector<data_row> kernel;
 for(int i=0;i<int(u.size());i++){
  data_row v;v[big+i]=1;
  for(int j=1;j<4;j++)for(int k=0;k<(int)u[i].size();k++)
  for(int b=0;b<int(u[i][k].size());b++){
   int t=u[i][k][b];if(!((t>>j)&1)||((t>>(j-1))&1))continue;
   M h=u[i];h[k][b]-=1<<(j-1);
   int s=normal(h[k],k==0);s*=order(h,1);
   if(s)inc(v,ids.emplace(make_pair(j,h),ids.size()).first->second,s);
  }
  while(v.begin()->first<big){
   int k=v.begin()->first;auto it=piv.find(k);
   if(it==piv.end()){piv.emplace(k,move(v));v.clear();break;}
   eliminate(v,it->second);
  }
  if(!v.empty()&&v.begin()->first>=big){
   data_row a;for(auto [j,b]:v)a[j-big]=b;kernel.push_back(move(a));
  }
 }
 return kernel;
}

struct Tile{
 int order[9],ends,flips,phase;
};
vector<Tile>& tiles(int n,int depth){
 static map<pair<int,int>,vector<Tile>> tab;
 auto [it,fresh]=tab.try_emplace({n,depth});auto&ret=it->second;
 if(!fresh)return ret;
 assert(n<=9);
 int p[9];iota(p,p+n,0);
 do{
  int seen=0,head=0,j=0,m=0;
  Tile q{};q.phase=sg(n);
  for(int i=0;i<n;i++)if(!(seen>>i&1)){
   int b=i;m++;head|=1<<j;q.phase=-q.phase;
   do{seen|=1<<b;q.order[j++]=b;b=p[b];}while(b!=i);
   q.ends|=1<<(j-1);
  }
  if(n-m<=depth)for(int k=0;k<(1<<n);k++)if(!(k&head)){q.flips=k;ret.push_back(q);}
 }while(next_permutation(p,p+n));
 return ret;
}
using V=unordered_map<string,ll>;
inline void put(V&v,const w&x,ll c){ll&r=v[x];r=ck(__int128(r)+c);}
w key(const M&v){
 w r;r.reserve(28);
 for(auto&t:v){r+=t;r+=char(0);}
 return r;
}
M decode(w a){
 M v;w p;for(char x:a)if(x)p+=x;else{v.push_back(p);p.clear();}
 if(!p.empty())abort();return v;
}
void expand(const M&v,int depth,ll c,V&out){
 int n=int(v.size())-1,s=!v[0].empty();w a[2][9];int d[9],p[9];
 for(int i=0;i<n;i++){
  a[0][i]=a[1][i]=v[i+1];reverse(a[1][i].begin(),a[1][i].end());
  d[i]=revsign(v[i+1]);p[i]=odds(v[i+1])&1;
 }
 M m;m.reserve(n+s);
 for(auto&q:tiles(n,depth+s)){
  m.clear();if(s)m.push_back(v[0]);
  w b;int h=q.phase,used=0;
  for(int j=0;j<n;j++){
   int i=q.order[j];if(p[i]){
    h*=sg(pc(used>>(i+1)));used|=1<<i;
   }
   int z=(q.flips>>j)&1;if(z)h*=d[i];b+=a[z][i];
   if((q.ends>>j)&1){
    if(!(h*=normal(b,true)))break;
    m.push_back(b);b.clear();
   }
  }
  if(h&&(h*=order(m)))put(out,key(m),c*h);
 }
}
void strip(V&v){for(auto it=v.begin();it!=v.end();){if(!it->second)it=v.erase(it);else it++;}}
int Kos(int a,int b){
 int h=0;for(int i=0;i<4;i++)if(a>>i&1)h+=pc(b&((1<<i)-1));return sg(h);
}
void diff(const M&m,ll c,V&out){
 int e=1;
 for(size_t j=0;j<m.size();j++)for(size_t i=0;i<m[j].size();i++){
  int a=m[j][i];
  for(int u=(a-1)&a;u;u=(u-1)&a){
   int b=a^u;M z=m;w&y=z[j];y[i]=char(u);y.insert(i+1,1,char(b));
   int s=sg(pc(u)-1)*Kos(u,b)*e;
   s*=normal(y,true);if(s&&(s*=order(z)))put(out,key(z),s*c);
  }
  if(f(a))e=-e;
 }
}
void diag(const M&m,ll c,V&out){
 M z=m;int s=1;
 for(auto&t:z){
  if(t.size()%2)return;
  for(int i=1;i<int(t.size());i++){
   int j=i;
   while(j&&t[j]<t[j-1]){
    if(f(t[j])&&f(t[j-1]))s=-s;
    swap(t[j],t[j-1]);j--;
   }
   if(j&&t[j]==t[j-1]&&f(t[j]))return;
  }
 }
 s*=order(z);if(s)put(out,w(1,char(16))+key(z),s*c);
}
void transform(const V&v,bool augmented,V&z){
 for(auto&[b,c]:v)if(c){auto m=decode(b);diff(m,c,z);if(augmented)diag(m,c,z);}
 strip(z);
}
struct Family{
 vector<M> dom;vector<data_row> a;
 Family(int rank,int in,int e){
  C c=in?C{2*rank,3,3,0}:C{2*rank-1,2,2,2};
  dom=domain(c,2*rank+2+e,rank);a=high(dom);
 }
};
// Second route. Insert the last block in the permutation instead of enumerating permutations.
// Canonicalization uses explicit inversion pairs and oriented index strings.
namespace replay {
int parity(const w&b){int e=0;for(int u:b)e^=(pc(u)+1)&1;return e;}
int rotate_min(w&b){
 int n=b.size(),ans=0;w best;
 for(int step:{1,-1})for(int i=0;i<n;i++){
  if(ans&&b[i]>best[0])continue;
  int neg=step<0?n:0;w q;
  for(int j=0;j<n;j++){
   int k=(i+step*j+n)%n;
   if(f(b[k]))for(int l=0;l<j;l++){
    int p=(i+step*l+n)%n;
    if(p>k&&f(b[p]))neg++;
   }
   q+=b[k];
  }
  int sign=sg(neg);
  if(best.empty()||q<best)best=q,ans=sign;
  else if(q==best&&sign!=ans)ans=0;
 }
 b=best;return ans;
}
int sort_traces(M&m){
 int s=1;
 for(int i=0;i<int(m.size());i++)if(parity(m[i]))
 for(int j=0;j<i;j++)if(parity(m[j])){
  if(m[j]==m[i])return 0;
  if(m[j]>m[i])s=-s;
 }
 sort(m.begin(),m.end());return s;
}
struct Cycle{vector<vector<int>> blocks;int sign;};
const vector<Cycle>& rec(int n,int gap){
 static map<pair<int,int>,vector<Cycle>> tab;
 auto [it,fresh]=tab.try_emplace({n,gap});auto&v=it->second;
 if(!fresh)return v;
 if(n==0){v.push_back({{},1});return v;}
 for(auto t:rec(n-1,gap)){
  t.blocks.push_back({n});v.push_back(move(t));
 }
 if(gap>0)for(const Cycle&old:rec(n-1,gap-1)){
  for(unsigned i=0;i<old.blocks.size();i++)for(unsigned j=1;j<=old.blocks[i].size();j++)
  for(int d:{n,-n}){
   Cycle t=old;t.blocks[i].insert(t.blocks[i].begin()+j,d);
   t.sign=-t.sign;v.push_back(move(t));
  }
 }
 return v;
}
void spread(const M&v,int depth,V&out){
 int n=v.size()-1;
 for(auto&pattern:rec(n,depth+int(!v[0].empty()))){
  int h=pattern.sign;M m;int used=0;
  if(!v[0].empty())m.push_back(v[0]);
  for(auto&cycle:pattern.blocks){
   w t;
   for(int j:cycle){
    int id=abs(j);
    if(parity(v[id])){
      for(int k=id+1;k<=n;k++)if((used>>k)&1)h=-h;
      used|=1<<id;
    }
    if(j>0)t+=v[id];
    else{
     int a=0;
     for(auto i=v[id].rbegin();i!=v[id].rend();++i){
      h=-h;if(f(*i)){if(a%2)h=-h;a++;}
      t+=*i;
     }
    }
   }
   h*=rotate_min(t);if(!h)break;
   m.push_back(move(t));
  }
  if(h&&(h*=sort_traces(m)))put(out,key(m),h);
 }
}
void apply(const V&v,bool augmented,V&out){
 for(auto&[b,c]:v)if(c){
  M m=decode(b);
  int phase=1;
  for(size_t j=0;j<m.size();j++)for(size_t k=0;k<m[j].size();k++){
   int x=m[j][k];
   if(pc(x)>1)for(int q=1;q<x;q++)if((q&x)==q){
    int p=x-q;int neg=pc(p)+1;
    for(int i=0;i<4;i++)if(q>>i&1)for(int h=i+1;h<4;h++)if(p>>h&1)neg++;
    M a=m;
    a[j]=m[j].substr(0,k)+char(p)+char(q)+m[j].substr(k+1);
    int s=rotate_min(a[j]);
    if(s&&(s*=sort_traces(a)))put(out,key(a),c*phase*s*sg(neg));
   }
   if(!(pc(x)&1))phase=-phase;
  }
  if(augmented){
   int s=1;
   for(auto&t:m){
    if(t.size()&1){s=0;break;}
    for(size_t j=0;j<t.size();j++)if(f(t[j]))
    for(size_t i=0;i<j;i++)if(f(t[i])){
     if(t[j]==t[i])s=0;else if(t[j]<t[i])s=-s;
    }
    sort(t.begin(),t.end());
   }
   if(s&&(s*=sort_traces(m)))put(out,w(1,char(16))+key(m),s*c);
  }
 }
 strip(out);
}
}
// Build feature rows in lexicographic order, including intermediate simple roots.
string create(int rank,int in,int e,int depth,int check){
 Family fam(rank,in,e);
 cerr<<"start "<<in<<e<<" dom "<<fam.dom.size()<<" highest "<<fam.a.size()<<" at "<<clock()<<endl;
 map<w,vector<pair<int,ll>>> matrix,coeff;
 vector<vector<pair<int,ll>>> mixes(fam.dom.size());
 for(int i=0;i<int(fam.a.size());i++)for(auto [j,c]:fam.a[i])mixes[j].emplace_back(i,c);
 vector<V> polys(fam.a.size());
 for(int j=0;j<int(fam.dom.size());j++)if(!mixes[j].empty()){
  V p;if(check)replay::spread(fam.dom[j],depth,p);else expand(fam.dom[j],depth,1,p);strip(p);
  for(auto&[h,v]:p)for(auto [i,c]:mixes[j])put(polys[i],h,ck(__int128(c)*v));
 }
 cerr<<"expanded "<<clock()<<endl;
 for(int i=0;i<int(fam.a.size());i++){
  V z;strip(polys[i]);if(check)replay::apply(polys[i],e==2,z);else transform(polys[i],e==2,z);
  if(!in&&e==2)for(auto&[k,v]:polys[i])coeff[k].emplace_back(i,v);
  polys[i].clear();
  for(auto&[k,v]:z)matrix[k].emplace_back(i,v);
 }
 ostringstream out;
 out<<fam.dom.size()<<" "<<fam.a.size()<<" "<<coeff.size()<<" "<<matrix.size()<<"\n";
 for(auto&m:fam.dom)out<<show(m)<<"\n";
 auto print=[&](auto& a){for(auto [i,c]:a)out<<" "<<i<<" "<<c;out<<"\n";};
 for(auto&row:fam.a)print(row);
 auto dump=[&](auto&r){for(auto&[k,v]:r){out<<(k[0]==16?"s":"t")<<show(decode(k.substr(k[0]==16)));print(v);}};
 dump(coeff);dump(matrix);if(!out)abort();
 cerr<<"out "<<coeff.size()<<" "<<matrix.size()<<" "<<clock()<<endl;return out.str();
}

extern "C" const char* tabulate(int r,int in,int e,int depth,int check){
 static string s;s=create(r,in,e,depth,check);return s.c_str();
}
