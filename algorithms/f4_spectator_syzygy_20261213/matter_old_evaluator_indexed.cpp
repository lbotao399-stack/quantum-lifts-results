// Literal full-word evaluation of the old 239-by-5 F4 dual.
#include "core.h"
#include "big.h"
#include "exactscalar.h"
using Pair=array<M,2>;
using Four=array<M,4>;
using Five=array<QQ,5>;
W wt(M m){W z{};FOR_MASK(m,a)z=z+w[a];return z;}
W wt(Pair p){return wt(p[0])+wt(p[1]);}
W minusw(W a){return W{}-a;}
long long ht(W a){long long s=0;for(int i=0;i<4;i++)for(int j=0;j<4;j++)s+=(long long)H[i][j]*a[i];return s;}
pair<M,int> mirror(M a){M b=0;int s=1;FOR_MASK(a,i){s*=conjsign[i]*sg(b,rev[i]);b|=bit(rev[i]);}return {b,s};}
template<class Fn>void act(Pair p,int a,Fn f){
 for(int i=0;i<2;i++)raising(p[i],a,[&](M m,int v){Pair q=p;q[i]=m;f(q,v);});
}
bool nz(const VQ& v){return any_of(v.begin(),v.end(),[](const QQ& q){return q!=0;});}
bool nz(const Five& v){return any_of(v.begin(),v.end(),[](const QQ& q){return q!=0;});}
// Enumerate the complete exterior-metric support by signed matchings.
array<vector<pair<int,int>>,52> metric_edges;
void init_metric_edges(){
 for(int i=0;i<52;i++){metric_edges[i].clear();for(int j=0;j<52;j++)if(B[i][j])metric_edges[i].emplace_back(j,B[i][j]);}
}
void metric_visit(M left,M right,int coefficient,map<M,int>& out){
 if(!left){out[right]+=coefficient;return;}
 int i=__builtin_ctzll(left);
 for(auto [j,v]:metric_edges[i])if(!(right&bit(j))){
   int sign=(pop(right>>(j+1))&1)?-1:1;
   metric_visit(left^bit(i),right|bit(j),coefficient*sign*v,out);
 }
}
map<M,int> metric_support(M word){
 if(metric_edges[4].empty())init_metric_edges();
 map<M,int> out;metric_visit(word,0,1,out);
 for(auto it=out.begin();it!=out.end();)if(!it->second)it=out.erase(it);else ++it;
 return out;
}
struct PairHash {
 size_t operator()(const Pair& p)const noexcept{
   uint64_t h=p[0]+0x9e3779b97f4a7c15ULL;
   h=(h^(h>>30))*0xbf58476d1ce4e5b9ULL;
   h=(h^(h>>27))*0x94d049bb133111ebULL;
   h^=h>>31;return h^(p[1]+0x9e3779b97f4a7c15ULL+(h<<6)+(h>>2));
 }
};
size_t inner_evictions=0,inner_base=0,inner_hits=0;
struct Extremal{
 W alpha;map<M,int> lo,hi;ZZ norm;
 QT seed;unordered_map<Pair,VQ,PairHash> memo;
};
Extremal cube(const IQ& q){return {q.wt,q.lo,q.hi,q.norm,{},{}};}
Extremal ghost(int i){
 Extremal t;t.alpha=minusw(wl[i]);t.lo[low[i]]=1;
 auto [m,s]=mirror(low[i]);t.hi[m]=s;t.norm=ZZ(s)*metric(low[i],m);assert(t.norm!=0);return t;
}
struct Block{
 W label;int ns,ng,off;bool loaded=false;vector<Extremal> scalar,gh;
 map<Four,Five> memo;
};
vector<Block> blocks;
vector<Five> K;
void readK(){
 ifstream in("kernel.txt");assert(in);K.resize(239);
 for(auto&row:K)for(auto&q:row){in>>q;assert(in&&q.get_den()==1);}
 string extra;assert(!(in>>extra));
 ifstream f("full.txt");int off=0;string s;int ng,ns,end;
 while(f>>s>>ng>>ns>>end){
   W label{};for(int j=0;j<4;j++)label[j]=s.at(j)-'0';
   assert(end-off==ng*ns);
   if(ng)blocks.push_back({label,ns,ng,off});
   off=end;
 }
 assert(off==239&&blocks.size()==35);
}
bool active(const Block& b){for(int k=b.off;k<b.off+b.ns*b.ng;k++)if(nz(K[k]))return true;return false;}
void load(Block& b){
 if(b.loaded)return;
 b.loaded=true;
 for(auto&q:q3)b.scalar.push_back(cube(q));
 for(int i=1;i<=2;i++)b.gh.push_back(ghost(i));
 // Read the previously certified old scalar highest input; no marked factor,
 // projected cochain, or selected subspace is constructed by this evaluator.
 ifstream in("qx/"+str(b.label));assert(in);
 size_t n;in>>n;
 for(size_t j=0;j<n;j++){
   M key;in>>key;int h=key>>60;assert(h>=0&&h<5);
   M m=key&((bit(52))-1);assert(pop(m)==3);
   VQ row(b.ns);for(auto&v:row)in>>v;assert(in);
   assert(wt(m)==b.label-b.scalar[h].alpha);
   assert(b.scalar[h].seed.emplace(m,move(row)).second);
 }
 string extra;assert(!(in>>extra));
 ifstream g("exact/"+str(b.label));int dim;g>>dim;assert(g&&dim==b.ng);
 int a;M m;
 while(g>>a>>m){
   int h=a==9?0:1;assert(a==9||a==17);
   assert((low[h+1]^low[0])==bit(a)&&pop(m)==5);
   VQ row(dim);for(auto&v:row){g>>v;v*=sg(low[0],a);}assert(g);
   assert(wt(m)==b.label-b.gh[h].alpha);
   assert(b.gh[h].seed.emplace(m,move(row)).second);
 }
}
// Evaluate one summand of a *known covector* on two literal words.
// This is scalar-valued transport, never an operator selecting cochains.
VQ extremal_eval(Extremal& a,Pair p,int n){
 auto it=a.memo.find(p);if(it!=a.memo.end()){
   ++inner_hits;
#ifdef FACTOR_BOUNDED_MEMO
   if(it->second.empty())return VQ(n); // exact zero, no allocated rational slots
#endif
   return it->second;
 }
 VQ out(n);W beta=wt(p[0]);W delta=a.alpha+beta;
 if(delta==W{}){
   ++inner_base;
   ZZ f=0;for(auto&[m,s]:a.hi)f+=ZZ(s)*metric(p[0],m);
   if(f!=0){
     QQ scale=QQ(f)/a.norm;
     for(auto [m,g]:metric_support(p[1])){
       auto it=a.seed.find(m);
       if(it!=a.seed.end())plusq(out,it->second,g*scale);
     }
   }
 }else if(ht(delta)>0){
   int d=c2(a.alpha)-c2(minusw(beta));
   if(d>0)for(int k=0;k<24;k++){
     int e=pos[k],f=neg[k];
     raising(p[0],f,[&](M x,int i){
       raising(p[1],e,[&](M y,int j){
         if(i&&j)plusq(out,extremal_eval(a,{x,y},n),QQ(-i*j*D[e][f]));
       });
     });
   }
   if(d>0)for(auto& v:out)v/=d;
 }
 #ifdef FACTOR_BOUNDED_MEMO
 // The cache is disposable: every entry is a deterministic exact evaluation.
 // No references to entries survive recursive calls (the return type is VQ).
 // Drop a fraction, not the entire deterministic memo. All entries remain
 // recomputable from exactly the same recursion. Resource cap is external.
 size_t cap=min<size_t>(2000000,6000000/max(1,n));
 if(a.memo.size()>=cap){
   size_t remove=cap/8;
   while(remove--){a.memo.erase(a.memo.begin());++inner_evictions;}
 }
 if(!nz(out))a.memo.emplace(p,VQ{});else a.memo.emplace(p,out);
#else
 a.memo.emplace(p,out);
#endif
 return out;
}
VQ high(vector<Extremal>& a,Pair p,int n){
 VQ out(n);for(auto&x:a)plusq(out,extremal_eval(x,p,n),1);return out;
}
Five pair_old(const Block& b,const VQ& s,const VQ& g){
 Five out{};assert(s.size()==b.ns&&g.size()==b.ng);
 for(int i=0;i<b.ns;i++)if(s[i]!=0)for(int j=0;j<b.ng;j++)if(g[j]!=0)
  for(int k=0;k<5;k++)out[k]+=s[i]*g[j]*K[b.off+i*b.ng+j][k];
 return out;
}
void plus5(Five& a,const Five& b,const QQ& x){if(x!=0)for(int k=0;k<5;k++)a[k]+=x*b[k];}
Five evaluate(Block& b,Pair s,Pair g){
 W beta=wt(s),delta=b.label+beta;
 Five out{};
 if(!active(b)||wt(g)!=minusw(beta)||ht(delta)<0||(ht(delta)==0&&delta!=W{}))return out;
 Four key{s[0],s[1],g[0],g[1]};
 auto it=b.memo.find(key);if(it!=b.memo.end())return it->second;
 if(delta==W{}){
   load(b);
   auto [u,i]=mirror(g[0]);auto [v,j]=mirror(g[1]);
   out=pair_old(b,high(b.scalar,s,b.ns),high(b.gh,{u,v},b.ng));
   for(auto&q:out)q*=i*j;
 }else{
   int d=c2(b.label)-c2(minusw(beta));
   if(d>0)for(int k=0;k<24;k++){
     int e=pos[k],f=neg[k];
     act(s,f,[&](Pair x,int i){
       act(g,e,[&](Pair y,int j){
         if(i&&j)plus5(out,evaluate(b,x,y),QQ(-i*j*D[e][f])/d);
       });
     });
   }
 }
 b.memo.emplace(key,out);return out;
}
Five old(Pair s,Pair g){
 Five out{};if(wt(s)+wt(g)!=W{})return out;
 for(auto&b:blocks)plus5(out,evaluate(b,s,g),1);
 return out;
}
void print(Five v){for(auto&q:v)cout<<" "<<q;cout<<'\n';}
Block& maximal(){
 Block* b=nullptr;for(auto&x:blocks)if(active(x)&&(!b||ht(x.label)>ht(b->label)))b=&x;
 assert(b);return *b;
}
VQ direct_seed(const Extremal& a,M word,int n){
 VQ v(n);for(auto&[m,row]:a.seed){int z=metric(word,m);if(z)plusq(v,row,z);}return v;
}
void top_control(){
 auto&b=maximal();load(b);
 size_t checked=0;bool found=false;
 for(auto&x:b.scalar){if(x.seed.empty())continue;
  for(auto&y:b.gh){if(y.seed.empty())continue;
   // Choose native second words by the fixed theta permutation. The
   // first scalar input is the entire original lowest vector, not a selected term.
   vector<M> sx,gy;for(auto&[m,row]:x.seed)if(nz(row))sx.push_back(m);
   for(auto&[m,row]:y.seed)if(nz(row))gy.push_back(m);
   sort(sx.begin(),sx.end());sort(gy.begin(),gy.end());
   for(M a:sx){auto [v,vs]=mirror(a);auto S=direct_seed(x,v,b.ns);
    for(M c:gy){auto [z,zs]=mirror(c);auto G=direct_seed(y,z,b.ng);
     auto [u,us]=mirror(y.lo.begin()->first);auto [q,qs]=mirror(z);
     Five expected=pair_old(b,S,G);for(auto&f:expected)f*=us*qs;
     if(!nz(expected))continue;
     Five actual{};
     for(auto&[m,f]:x.lo)plus5(actual,old({m,v},{u,q}),f);
     assert(actual==expected);
     ++checked;found=true;
     cout<<"TOP "<<str(b.label)<<" "<<str(x.alpha)<<" "<<str(y.alpha)<<" "<<v<<" "<<u<<" "<<q;
     print(actual);
     // A second literal test checks simultaneous column swap; both lengths
     // three and five are odd, but the invariant scalar determinants commute.
     Five exchanged{};
     for(auto&[m,f]:x.lo)plus5(exchanged,old({v,m},{u,q}),f);
     assert(exchanged==actual);
     cout<<"SWAP "<<str(b.label);print(exchanged);
     break;
    }if(found)break;
   }if(found)break;
  }if(found)break;
 }
 assert(found&&checked==1);
 cout<<"ACTUAL_TOP_CONTROL_OK "<<str(b.label)<<" 5 columns, complete old type sum\n";
}
// Literal matter fan evaluated on demand; original arithmetic numerator 2F.
// No homogeneous parameter is chosen, and all seven positions are evaluated.
Five matter(int a,int b,Pair s,Pair g){
 Five out{};
 auto emit=[&](int c,Pair t,int mul){
  for(int i=0;i<52;i++)for(auto[j,d]:du[i])
   for(auto[u,x]:Lie[i][a])for(auto[v,y]:Lie[j][c]){
    auto term=[&](int U,int V){
     if((g[0]&bit(U))||(g[1]&bit(V)))return;
     int sign=sg(g[0],U)*sg(g[1],V);
     plus5(out,old(t,{g[0]|bit(U),g[1]|bit(V)}),QQ(mul*sign*d*x*y));
    };
    term(u,v);term(v,u);
   }
 };
 emit(b,s,3);
 for(int col=0;col<2;col++)FOR_MASK(s[col],c){
   M rest=s[col]^bit(c);if(rest&bit(b))continue;
   Pair t=s;t[col]=rest|bit(b);emit(c,t,sg(s[col],c)*sg(rest,b));
 }
 return out;
}
int main(int argc,char**argv){
 assert(argc==2);string mode=argv[1];startq();readK();
 for(int e:pos)assert(ht(w[e])>0);
 for(auto&b:blocks)assert(ht(b.label)>=0);
 if(mode=="--plan"){auto&b=maximal();cout<<str(b.label)<<" "<<b.off<<" "<<b.ns<<" "<<b.ng<<" "<<ht(b.label)<<'\n';return 0;}
 if(mode=="--top-control"){top_control();return 0;}
 assert(mode=="--old"||mode=="--matter");
 M x,y,u,v;int a=0,b=0;
 while(true){
  if(mode=="--matter"){if(!(cin>>a>>b))break;assert(a>=0&&a<52&&b>=0&&b<52);}
  if(!(cin>>x>>y>>u>>v))break;
  assert(pop(x)==3&&pop(y)==3&&pop(u)==(mode=="--old"?5:4)&&pop(v)==pop(u));
  assert(((x|y|u|v)>>52)==0);
  print(mode=="--old"?old({x,y},{u,v}):matter(a,b,{x,y},{u,v}));
 }
 assert(cin.eof());
}
