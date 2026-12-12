#include<bits/stdc++.h>
#ifdef NDEBUG
#error Assertions are required for this proof.
#endif
using namespace std;
using W=array<int,4>;
using M=uint64_t;
template<class T>using Dict=unordered_map<M,T>;
using Op=vector<pair<int,int>>;
using S=Dict<int>;
using Row=vector<int>;
int P=1009;
int red(int64_t x){x%=P;return x<0?x+P:x;}
int inv(int x){x=red(x);assert(x);int a=P-2,r=1;for(;a;a/=2){if(a&1)r=red((int64_t)x*r);x=red((int64_t)x*x);}return r;}
W operator+(W a,W b){for(int i=0;i<4;i++)a[i]+=b[i];return a;}
W operator-(W a,W b){for(int i=0;i<4;i++)a[i]-=b[i];return a;}
int E[4],F[4],B[52][52],D[52][52],den[52];
Op Lie[52][52],du[52];
W w[52],wl[3];
M low[3];
int pos[24],neg[24];
struct Type{W wt;int copies;};
vector<Type>types;
void init(){
 ifstream in("colour.dat");for(int&x:E)in>>x;for(int&x:F)in>>x;
 for(W&v:w)for(int&x:v)in>>x;
 for(int i=0;i<52;i++)for(int j=0;j<52;j++){
   int n;in>>n;while(n--){int x,y;in>>x>>y;Lie[i][j].emplace_back(x,y);}
   in>>B[i][j]>>D[i][j];if(D[i][j])du[i].emplace_back(j,D[i][j]);
 }
 for(int i=0;i<3;i++){in>>low[i];for(int&x:wl[i])in>>x;}
 for(int&x:den)in>>x;for(int i=0;i<24;i++)in>>pos[i]>>neg[i];
 assert(in);
}
inline M bit(int a){return 1ULL<<a;}
int pop(M m){return __builtin_popcountll(m);}
int sg(M m,int a){return (pop(m&(bit(a)-1))&1)?-1:1;}
#define FOR_MASK(m,a) for(M keep_##a=(m),a;keep_##a&&((a=__builtin_ctzll(keep_##a)),1);keep_##a&=(keep_##a-1))
template<class Func>void raising(M v,int e,const Func&f){
 int sign=1;FOR_MASK(v,a){
 M rest=v^bit(a);for(auto [b,c]:Lie[e][a])if(!(rest&bit(b)))f(rest|bit(b),sign*sg(rest,b)*c); sign=-sign;
 }
}
template<class Func>void contraction(M v,const Func&f){
 int sign=1;FOR_MASK(v,a){
 M rest=v^bit(a);int s=sign;FOR_MASK(rest&(M(-2)<<a),b){
    for(auto[t,c]:Lie[a][b])f((rest^bit(b))|(M(t)<<52),c*s*sign);
    s=-s;
 } sign=-sign;
 }
}
map<W,vector<M>> weights;
void wed(int n,int first,W v,M m){
 if(!n){weights[v].push_back(m);return;}
 for(int a=first;a<53-n;a++)wed(n-1,a+1,v+w[a],m|bit(a));
}
using sparse=vector<pair<int,int>>;
using Sp=vector<sparse>;
struct Elim{
 int n,r=0;
 vector<sparse> pv;
 vector<int> posn,order;
 vector<int> buf,nd;
 vector<int> index;
 vector<int> cnt;
 vector<M> labels;
 vector<M> cert;
 vector<int> pivots;
 Elim(int n):n(n),pv(n),posn(n,-1),buf(n),index(n),cnt(n){}
 void setup(Sp &rows){
   for(auto&r:rows)for(auto[a,x]:r)cnt[a]++;
 }
 void step(const sparse& row,M label=0){
   for(auto[a,x]:row)if(x){
     if(!index[a]){nd.push_back(a);index[a]=1;}
     int64_t v=int64_t(buf[a])+x;buf[a]=abs(v)>1500000000?red(v):int(v);
   }
   order.clear();
   priority_queue<int> queue;
   auto schedule=[&](int a){
      if(posn[a]>=0)queue.push(-posn[a]);else order.push_back(a);
   };
   for(int a:nd)schedule(a);
   while(!queue.empty()){
     int a=pivots[-queue.top()];queue.pop();
     int z=red(-buf[a]);buf[a]=0;
     if(z){
       for(auto[b,x]:pv[a]){
          if(!index[b]){nd.push_back(b);index[b]=1;schedule(b);}
          int64_t v=buf[b]+(int64_t)x*z;
          buf[b]= v>1500000000?red(v):int(v);
       }
     }
   }
   int best=-1;
   for(int a:order){
      buf[a]=red(buf[a]);
      if(buf[a]&&(best<0||cnt[a]<cnt[best]))best=a;
   }
   if(best>=0){
      int z=inv(buf[best]);
      for(int a:order)if(a!=best&&buf[a])pv[best].push_back({a,red((int64_t)z*buf[a])});
      if(pv[best].empty())pv[best].push_back({best,0});
      cert.push_back(label);pivots.push_back(best);posn[best]=r++;
   }
   for(int a:nd){index[a]=0;buf[a]=0;}
   nd.clear();
 }
 int nullity(){return n-r;}
 vector<Row> kernel(){
   vector<Row>K(n,Row(n-r));int k=0;
   for(int a=0;a<n;a++)if(posn[a]<0)K[a][k++]=1;
   for(int i=r-1;i>=0;i--){
      int a=pivots[i];auto&z=K[a];
      for(auto[b,x]:pv[a])if(x)for(int j=0;j<n-r;j++)z[j]=red(z[j]-(int64_t)x*K[b][j]);
   }
   return K;
 }
};
// Integral simple-root powers on the native exterior basis.
void power(M v,int a,int n,int k,S&out){
 if(n==0){out[v]+=k;return;}
 raising(v,a,[&](M m,int x){power(m,a,n-1,k*x,out);});
}
int H[4][4],rev[52],conjsign[52];
int c2(W x){
 int v=0;for(int i=0;i<4;i++)for(int j=0;j<4;j++)v+=H[i][j]*x[i]*(x[j]+2);
 assert(!(v%2));return v/2;
}
bool dom(W v){return *min_element(v.begin(),v.end())>=0;}
string str(W w){string z;for(int i:w)z+=to_string(i);return z;}
void extra(){
 ifstream f("extra.dat");for(auto&u:H)for(auto&x:u)f>>x;
 for(int i=0;i<52;i++)f>>rev[i]>>conjsign[i];
 int n;f>>n;types.resize(n);
 for(auto&t:types){for(auto&x:t.wt)f>>x;f>>t.copies;}assert(f&&n==53);
}
int metric(M a,M b){
 if(!a)return int(b==0);
 int i=__builtin_ctzll(a);int z=0;
 FOR_MASK(b,j)if(B[i][j])z+=sg(b,j)*B[i][j]*metric(a^bit(i),b^bit(j));
 return z;
}
set<W>next_weights(W wt){
 set<W>r;
 for(auto x:w)if(dom(wt+x))r.insert(wt+x);
 return r;
}

