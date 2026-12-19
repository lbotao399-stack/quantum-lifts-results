// Transport the COMPLETE highest four-plus-four ghost tensor as a factor.
// The positive-root action on it is exactly zero, so only the two emitted
// adjoint colours are raised in the inherited old-dual Casimir recurrence.
#define FACTOR_BOUNDED_MEMO
#define main literal_main
#include "matter_old_evaluator_integer.cpp"
#undef main
#include <set>
#include <unordered_map>
#include <unordered_set>
#include <cstdio>
#include <cstdlib>
#include <sys/resource.h>

using Mark=array<int,2>;
map<Pair,QQ> tensor;
W lambda;
struct FourHash {
 size_t operator()(const Four& key) const noexcept {
   uint64_t h=0x9e3779b97f4a7c15ULL;
   for(uint64_t x:key){
     x+=0x9e3779b97f4a7c15ULL;x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;
     x=(x^(x>>27))*0x94d049bb133111ebULL;x^=x>>31;
     h^=x+0x9e3779b97f4a7c15ULL+(h<<6)+(h>>2);
   }
   return size_t(h);
 }
};
map<int,unordered_map<Four,Five,FourHash>> fact_memo;
map<int,unordered_set<Four,FourHash>> zero_memo;
struct Route { int root; Mark child; int coefficient; };
struct MarkNode { int denominator=0; bool terminal=false; vector<Route> routes; };
array<MarkNode,2704> mark_nodes;
using Lowerings=array<vector<pair<M,int>>,24>;
unordered_map<M,Lowerings> lowering_cache;
const Lowerings& lowerings(M mask) {
 auto it=lowering_cache.find(mask);
 if(it!=lowering_cache.end())return it->second;
 Lowerings out;
 for(int k=0;k<24;k++)raising(mask,neg[k],[&](M x,int v){if(v)out[k].emplace_back(x,v);});
 return lowering_cache.emplace(mask,move(out)).first->second;
}
map<int,vector<unsigned char>> mark_possible;
Block* current_block=nullptr;
size_t cache_resets=0;

// Exact directed support: every non-base recurrence raises one emitted mark.
// Backward reachability from ALL compatible terminal mark pairs therefore
// proves zero when no such terminal can occur. It never restricts a cochain.
void support(Block& b){
 vector<int> pred[52];
 for(int e:pos)for(int a=0;a<52;a++)for(auto[z,v]:Lie[e][a])
    if(v)pred[z].push_back(a);
 for(auto&v:pred){sort(v.begin(),v.end());v.erase(unique(v.begin(),v.end()),v.end());}
 auto& P=mark_possible[b.off];P.assign(2704,0);vector<int> todo;
 auto add=[&](int a,int c){int i=52*a+c;if(!P[i]){P[i]=1;todo.push_back(i);}};
 for(int a=0;a<52;a++)for(int c=0;c<52;c++)if(lambda+w[a]+w[c]==b.label)add(a,c);
 for(size_t i=0;i<todo.size();i++){
   int a=todo[i]/52,c=todo[i]%52;
   for(int z:pred[a])add(z,c);
   for(int z:pred[c])add(a,z);
 }
 // Independent fixed-point check: no omitted node has an edge to a retained
 // node, and all terminal pairs are retained.
 for(int a=0;a<52;a++)for(int c=0;c<52;c++)if(!P[52*a+c]){
   assert(lambda+w[a]+w[c]!=b.label);
   for(int e:pos){
     for(auto[z,v]:Lie[e][a])if(v)assert(!P[52*z+c]);
     for(auto[z,v]:Lie[e][c])if(v)assert(!P[52*a+z]);
   }
 }
 // Compute all possible mark transitions once.  The weight of the
 // scalar pair is the negative of the complete ghost-factor weight.
 for(auto& node:mark_nodes)node=MarkNode{};
 size_t edges=0;
 for(int i:todo){
   Mark m{i/52,i%52};
   W gamma=lambda+w[m[0]]+w[m[1]],delta=b.label-gamma;
   auto& node=mark_nodes[i];
   if(delta==W{}){node.terminal=true;continue;}
   if(ht(delta)<=0)continue;
   int d=c2(b.label)-c2(gamma);
   if(d<=0)continue;
   node.denominator=d;
   for(int k=0;k<24;k++)for(int j=0;j<2;j++)
     for(auto [v,a]:Lie[pos[k]][m[j]])if(a){
       Mark y=m;y[j]=v;
       if(P[52*y[0]+y[1]]){
         node.routes.push_back({k,y,-a*D[pos[k]][neg[k]]});++edges;
       }
     }
 }
 cerr<<"MARK_SUPPORT "<<str(b.label)<<" "<<todo.size()<<" 2704 ROUTES "<<edges<<"\n";
}
map<int,map<Mark,VQ>> ghost_memo;
map<int,map<Pair,VQ>> scalar_memo;

void read_tensor(){
 size_t n;cin>>n;assert(n>0);
 bool first=true;
 for(size_t j=0;j<n;j++){
   M u,v;QQ c;cin>>u>>v>>c;assert(cin&&c!=0&&pop(u)==4&&pop(v)==4);
   assert(((u|v)>>52)==0);
   W t=wt(Pair{u,v});if(first){lambda=t;first=false;}assert(t==lambda);
   assert(tensor.emplace(Pair{u,v},c).second);
 }
 assert(dom(lambda));
 // Test the entire tensor against every positive root, not just simple roots.
 for(int e:pos){
   map<Pair,QQ> z;
   for(auto&[g,c]:tensor)act(g,e,[&](Pair q,int x){z[q]+=c*x;});
   for(auto&[q,c]:z)assert(c==0);
 }
 cerr<<"FACTOR_HIGHEST "<<str(lambda)<<" "<<tensor.size()<<" 24\n";
}
// Exact transpose of the already certified integer Casimir recurrence.
// This evaluates a complete linear combination of literal arguments.
// No new basis selection or restriction of any unknown.
#include <cassert>
#include <map>
#include <unordered_map>
#include "exact_spill_frontier.h"
// Identical normalized integer transport with bounded pending state count.
// The exact coefficient sum is combined across all spilled runs before
// a height is processed.  Strict root-height descent guarantees completeness.
static VQ spill_batch_extremal(Extremal& a,const vector<pair<Pair,QQ>>& input,int n,size_t cap){
    ZZ common=1;
    vector<pair<Pair,QQ>> starts;
    for(const auto& [p,c]:input){
        const auto& scale=scale_at(a,wt(p[0]));
        if(!scale.possible||c==0)continue;
        QQ x=c/scale.denominator;
        ZZ d=x.get_den();
        mpz_lcm(common.get_mpz_t(),common.get_mpz_t(),d.get_mpz_t());
        starts.emplace_back(p,move(x));
    }
    ExactSpillFrontier frontier(cap);
    for(const auto& [p,x]:starts){
        ZZ d=x.get_den();assert(common%d==0);
        long long h=ht(a.alpha+wt(p[0]));assert(h>=0);
        frontier.add(h,{p[0],p[1]},x.get_num()*(common/d));
    }
    VZ total(n);size_t visits=0,edges=0,terminal=0;
    frontier.drain([&](long long h,const ExactSpillFrontier::Key& key,const ZZ& c){
        Pair p{M(key[0]),M(key[1])};
        ++visits;const auto& scale=scale_at(a,wt(p[0]));assert(scale.possible);
        assert(h==ht(a.alpha+wt(p[0])));
        if(scale.terminal){
            assert(h==0);++terminal;
            VZ v=extremal_integer(a,p,n);
            if(!v.empty())for(int j=0;j<n;j++)total[j]+=c*v[j];
            return;
        }
        assert(h>0);
        for(int k=0;k<24;k++)if(scale.multiplier[k]!=0){
            int e=pos[k],f=neg[k];long long next=h-ht(w[e]);assert(next>=0&&next<h);
            ZZ base=c*scale.multiplier[k]*(-D[e][f]);
            raising(p[0],f,[&](M x,int i){
                raising(p[1],e,[&](M y,int j){
                    if(i&&j){frontier.add(next,{x,y},base*(i*j));++edges;}
                });
            });
        }
    });
    VQ out(n);
    for(int j=0;j<n;j++){out[j]=QQ(total[j],common);out[j].canonicalize();}
    cerr<<"SPILL_GHOST "<<starts.size()<<" "<<visits<<" "<<edges<<" "<<terminal
        <<" PEAK "<<frontier.peak<<" RUNS "<<frontier.spills<<" MERGES "<<frontier.merges
        <<" WRITTEN "<<frontier.written<<" READ "<<frontier.read<<"\n";
    return out;
}
static VQ batch_extremal(Extremal& a, const vector<pair<Pair,QQ>>& input,int n){
    if(const char* s=getenv("F4_SPILL_FRONTIER")){
        char* end=nullptr;unsigned long cap=strtoul(s,&end,10);
        assert(end&&*end==0&&cap>0);
        return spill_batch_extremal(a,input,n,cap);
    }
    using Layer=unordered_map<Pair,ZZ,PairHash>;
    map<long long,Layer,greater<long long>> layers;
    ZZ common=1;
    vector<pair<Pair,QQ>> starts;
    for(const auto& [p,c]:input){
        const auto& scale=scale_at(a,wt(p[0]));
        if(!scale.possible||c==0)continue;
        QQ x=c/scale.denominator;
        ZZ d=x.get_den();
        mpz_lcm(common.get_mpz_t(),common.get_mpz_t(),d.get_mpz_t());
        starts.emplace_back(p,move(x));
    }
    auto add=[](Layer& L,const Pair& p,const ZZ& x){
        if(x==0)return;
        auto [it,new_entry]=L.try_emplace(p,x);
        if(!new_entry){it->second+=x;if(it->second==0)L.erase(it);}
    };
    for(const auto& [p,x]:starts){
        ZZ d=x.get_den();assert(common%d==0);
        long long h=ht(a.alpha+wt(p[0]));assert(h>=0);
        add(layers[h],p,x.get_num()*(common/d));
    }
    VZ total(n);size_t visits=0,edges=0,terminal=0,peak=0;
    while(!layers.empty()){
        auto it=layers.begin();long long h=it->first;
        Layer L=move(it->second);layers.erase(it);
        peak=max(peak,L.size());
        for(const auto& [p,c]:L){
            ++visits;const auto& scale=scale_at(a,wt(p[0]));assert(scale.possible);
            if(scale.terminal){
                assert(h==0);++terminal;
                VZ v=extremal_integer(a,p,n);
                if(!v.empty())for(int j=0;j<n;j++)total[j]+=c*v[j];
                continue;
            }
            assert(h>0);
            for(int k=0;k<24;k++)if(scale.multiplier[k]!=0){
                int e=pos[k],f=neg[k];long long next=h-ht(w[e]);assert(next>=0&&next<h);
                ZZ base=c*scale.multiplier[k]*(-D[e][f]);
                raising(p[0],f,[&](M x,int i){
                    raising(p[1],e,[&](M y,int j){
                        if(i&&j){add(layers[next],{x,y},base*(i*j));++edges;}
                    });
                });
            }
        }
    }
    VQ out(n);
    for(int j=0;j<n;j++){out[j]=QQ(total[j],common);out[j].canonicalize();}
    cerr<<"BATCH_GHOST "<<starts.size()<<" "<<visits<<" "<<edges<<" "<<terminal<<" "<<peak<<"\n";
    return out;
}
const VQ& fact_ghost(Block& b,Mark m){
    auto& memo=ghost_memo[b.off];
    auto it=memo.find(m);if(it!=memo.end())return it->second;
    load(b);VQ out(b.ng);
    vector<pair<Pair,QQ>> input;input.reserve(tensor.size());
    for(auto&[g,c]:tensor){
        int p=m[0],q=m[1];
        if((g[0]&bit(p))||(g[1]&bit(q)))continue;
        auto [u,i]=mirror(g[0]|bit(p));auto [v,j]=mirror(g[1]|bit(q));
        input.emplace_back(Pair{u,v},c*sg(g[0],p)*sg(g[1],q)*i*j);
    }
    for(auto& a:b.gh)plusq(out,batch_extremal(a,input,b.ng),1);
    // Optional actual native check against the original pointwise evaluator.
    if(getenv("F4_BATCH_COMPARE")){
        VQ direct(b.ng);
        for(const auto& [p,c]:input)plusq(direct,high(b.gh,p,b.ng),c);
        assert(direct==out);
        cerr<<"BATCH_NATIVE_COMPARE "<<str(b.label)<<" "<<m[0]<<" "<<m[1]<<" "<<b.ng<<"\n";
    }
    return memo.emplace(m,move(out)).first->second;
}
const VQ& fact_scalar(Block& b,Pair s){
 auto& memo=scalar_memo[b.off];
 auto it=memo.find(s);if(it!=memo.end())return it->second;
 load(b);
 if(memo.size()>=min<size_t>(200000,2000000/max(1,b.ns))){memo.clear();++cache_resets;}
 return memo.emplace(s,high(b.scalar,s,b.ns)).first->second;
}
Five fact_eval(Block& b,Pair s,Mark m){
 const auto& node=mark_nodes[52*m[0]+m[1]];
 Five out{};
 if(!node.terminal && (!node.denominator||node.routes.empty()))return out;
 Four key{s[0],s[1],M(m[0]),M(m[1])};
 auto& memo=fact_memo[b.off];auto it=memo.find(key);
 if(it!=memo.end())return it->second;
 auto& zeros=zero_memo[b.off];if(zeros.count(key))return out;
 if(node.terminal){
   const auto& S=fact_scalar(b,s);
   const auto& G=fact_ghost(b,m);
   out=pair_old(b,S,G);
 }else{
   // Each lowering and matching raising preserves the full total weight.
   // Sum integral root coefficients first; the Casimir denominator is
   // common to this entire node, so division is performed just once.
   const auto& A=lowerings(s[0]);const auto& B=lowerings(s[1]);
   for(const auto& r:node.routes){
     for(auto [x,i]:A[r.root])plus5(out,fact_eval(b,{x,s[1]},r.child),QQ(i*r.coefficient));
     for(auto [x,i]:B[r.root])plus5(out,fact_eval(b,{s[0],x},r.child),QQ(i*r.coefficient));
   }
   for(auto& v:out)v/=node.denominator;
 }
 if(memo.size()+zeros.size()>=4000000){
   for(size_t k=0;k<500000;k++){
     if(!zeros.empty())zeros.erase(zeros.begin());
     else memo.erase(memo.begin());
   }
   ++cache_resets;
 }
 if(nz(out))memo.emplace(key,out);else zeros.insert(key);
 return out;
}
Five fact_old(Pair s,Mark m){
 Five out{};
 if(wt(s)+lambda+w[m[0]]+w[m[1]]!=W{})return out;
 assert(current_block);
 plus5(out,fact_eval(*current_block,s,m),1);
 return out;
}
Five fact_matter(int a,int b,Pair s){
 Five out{};
 auto emit=[&](int c,Pair t,int mul){
  for(int i=0;i<52;i++)for(auto[j,d]:du[i])
   for(auto[u,x]:Lie[i][a])for(auto[v,y]:Lie[j][c]){
     plus5(out,fact_old(t,{u,v}),QQ(mul*d*x*y));
     plus5(out,fact_old(t,{v,u}),QQ(mul*d*x*y));
   }
 };
 emit(b,s,3);
 for(int col=0;col<2;col++)FOR_MASK(s[col],c){
   M rest=s[col]^bit(c);if(rest&bit(b))continue;
   Pair t=s;t[col]=rest|bit(b);emit(c,t,sg(s[col],c)*sg(rest,b));
 }
 return out;
}
// On actual native metric: all triples, deterministic quintuple words,
// and every possible Cartan completion of their forced opposite-root support.
void indexed_metric_control(){
 size_t checks=0,words=0,nonzero=0;
 for(int i=0;i<52;i++)for(int j=0;j<52;j++)if(i>=4||j>=4){
   if(B[i][j])assert(i>=4&&j>=4&&w[i]+w[j]==W{});
 }
 for(int i=4;i<52;i++)assert(metric_edges[i].size()==1);
 auto test=[&](M u){
   M roots=0;int cart=0;
   FOR_MASK(u,i)if(i<4)++cart;else roots|=bit(metric_edges[i][0].first);
   auto s=metric_support(u);map<M,int> direct;
   for(M cm=0;cm<16;cm++)if(pop(cm)==cart){
     M v=roots|cm;int x=metric(u,v);++checks;
     if(x){direct[v]=x;++nonzero;}
   }
   assert(s==direct);++words;
 };
 for(int i=0;i<52;i++)for(int j=i+1;j<52;j++)for(int k=j+1;k<52;k++)test(bit(i)|bit(j)|bit(k));
 uint64_t seed=1729;
 for(int t=0;t<20000;t++){
   M u=0;while(pop(u)<5){seed=seed*6364136223846793005ULL+1442695040888963407ULL;u|=bit((seed>>32)%52);}
   test(u);
 }
 assert(words==42100);
 cout<<"INDEXED_NATIVE_METRIC_OK "<<words<<" "<<checks<<" "<<nonzero<<"\n";
}
int main(int argc,char**argv){
 if(argc==2&&string(argv[1])=="--indexed-metric-control"){startq();init_metric_edges();indexed_metric_control();return 0;}
 if(argc!=2||string(argv[1])!="--factor")return literal_main(argc,argv);
 startq();init_metric_edges();readK();read_tensor();
 struct Query{string mode;Pair s;Mark m;};
 vector<Query> queries;string mode;
 while(cin>>mode){
   M x,y;int a,b;cin>>x>>y>>a>>b;
   assert(cin&&pop(x)==3&&pop(y)==3&&((x|y)>>52)==0);
   assert(a>=0&&a<52&&b>=0&&b<52&&(mode=="F"||mode=="M"));
   queries.push_back({mode,{x,y},{a,b}});
 }
 assert(cin.eof());vector<Five> out(queries.size());
 size_t nm=0,ng=0;
 for(auto& block:blocks)if(active(block)){
   current_block=&block;support(block);
   size_t i=0;vector<Five> contribution(queries.size());
   for(auto& q:queries){
     Five a=q.mode=="F"?fact_old(q.s,q.m):fact_matter(q.m[0],q.m[1],q.s);
     contribution[i]=a;plus5(out[i],a,1);++i;
   }
   // A finished block is a complete exact additive contribution,
   // never a complete RHS by itself.  Atomic publication permits audit
   // even if the enclosing process is interrupted at a later block.
   if(const char* dir=getenv("F4_CHECKPOINT_DIR")){
     string name=string(dir)+"/block-"+str(block.label)+".txt";
     ofstream f(name+".tmp");assert(f);
     f<<str(block.label)<<" "<<contribution.size()<<"\n";
     for(const auto& v:contribution){for(const auto& x:v)f<<x<<" ";f<<"\n";}
     f.close();assert(f);assert(rename((name+".tmp").c_str(),name.c_str())==0);
   }
   nm+=fact_memo[block.off].size()+zero_memo[block.off].size();
   ng+=ghost_memo[block.off].size();
   struct rusage ru{};getrusage(RUSAGE_SELF,&ru);
   cerr<<"BLOCK_COMPLETE "<<str(block.label)<<" "<<i<<" "<<fact_memo[block.off].size()
       <<" "<<zero_memo[block.off].size()<<" RSS_KIB "<<ru.ru_maxrss
       <<" RESETS "<<cache_resets<<"\n";
   fact_memo.erase(block.off);zero_memo.erase(block.off);ghost_memo.erase(block.off);
   cerr<<"INDEXED_INNER "<<str(block.label)<<" HITS "<<inner_hits<<" BASE "<<inner_base<<" EVICT "<<inner_evictions<<"\n";
   scalar_memo.erase(block.off);mark_possible.erase(block.off);
   block.scalar.clear();block.gh.clear();block.loaded=false;
 }
 current_block=nullptr;
 for(auto& v:out)print(v);
 cerr<<"FACTOR_QUERIES "<<queries.size()<<" MEMO "<<nm<<" GHOST_BASE "<<ng<<"\n";
}
