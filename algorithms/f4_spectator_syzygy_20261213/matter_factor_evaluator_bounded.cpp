// Transport the COMPLETE highest four-plus-four ghost tensor as a factor.
// The positive-root action on it is exactly zero, so only the two emitted
// adjoint colours are raised in the inherited old-dual Casimir recurrence.
#define FACTOR_BOUNDED_MEMO
#define main literal_main
#include "matter_old_evaluator.cpp"
#undef main
#include <set>
#include <sys/resource.h>

using Mark=array<int,2>;
map<Pair,QQ> tensor;
W lambda;
map<int,map<Four,Five>> fact_memo;
map<int,set<Four>> zero_memo;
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
 cerr<<"MARK_SUPPORT "<<str(b.label)<<" "<<todo.size()<<" 2704\n";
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
const VQ& fact_ghost(Block& b,Mark m){
 auto& memo=ghost_memo[b.off];
 auto it=memo.find(m);if(it!=memo.end())return it->second;
 load(b);VQ out(b.ng);
 for(auto&[g,c]:tensor){
   int p=m[0],q=m[1];
   if((g[0]&bit(p))||(g[1]&bit(q)))continue;
   auto [u,i]=mirror(g[0]|bit(p));auto [v,j]=mirror(g[1]|bit(q));
   plusq(out,high(b.gh,{u,v},b.ng),c*sg(g[0],p)*sg(g[1],q)*i*j);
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
 W beta=wt(s),delta=b.label+beta;
 Five out{};
 if(!active(b)||!mark_possible.at(b.off)[52*m[0]+m[1]]||lambda+w[m[0]]+w[m[1]]!=minusw(beta)||
    ht(delta)<0||(ht(delta)==0&&delta!=W{}))return out;
 Four key{s[0],s[1],M(m[0]),M(m[1])};
 auto& memo=fact_memo[b.off];
 auto it=memo.find(key);if(it!=memo.end())return it->second;
 auto& zeros=zero_memo[b.off];if(zeros.count(key))return out;
 if(delta==W{}){
   const auto& S=fact_scalar(b,s);
   const auto& G=fact_ghost(b,m);
   out=pair_old(b,S,G);
 }else{
   int d=c2(b.label)-c2(minusw(beta));
   if(d>0)for(int k=0;k<24;k++){
     int e=pos[k],f=neg[k];
     act(s,f,[&](Pair x,int i){
       for(int j=0;j<2;j++)for(auto [v,a]:Lie[e][m[j]]){
         Mark y=m;y[j]=v;
         plus5(out,fact_eval(b,x,y),QQ(-i*a*D[e][f])/d);
       }
     });
   }
 }
 if(memo.size()+zeros.size()>=1500000){memo.clear();zeros.clear();++cache_resets;}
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
int main(int argc,char**argv){
 if(argc!=2||string(argv[1])!="--factor")return literal_main(argc,argv);
 startq();readK();read_tensor();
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
   size_t i=0;
   for(auto& q:queries){
     Five a=q.mode=="F"?fact_old(q.s,q.m):fact_matter(q.m[0],q.m[1],q.s);
     plus5(out[i],a,1);++i;
   }
   nm+=fact_memo[block.off].size()+zero_memo[block.off].size();
   ng+=ghost_memo[block.off].size();
   struct rusage ru{};getrusage(RUSAGE_SELF,&ru);
   cerr<<"BLOCK_COMPLETE "<<str(block.label)<<" "<<i<<" "<<fact_memo[block.off].size()
       <<" "<<zero_memo[block.off].size()<<" RSS_KIB "<<ru.ru_maxrss
       <<" RESETS "<<cache_resets<<"\n";
   fact_memo.erase(block.off);zero_memo.erase(block.off);ghost_memo.erase(block.off);
   scalar_memo.erase(block.off);mark_possible.erase(block.off);
   block.scalar.clear();block.gh.clear();block.loaded=false;
 }
 current_block=nullptr;
 for(auto& v:out)print(v);
 cerr<<"FACTOR_QUERIES "<<queries.size()<<" MEMO "<<nm<<" GHOST_BASE "<<ng<<"\n";
}
