// Transport the COMPLETE highest four-plus-four ghost tensor as a factor.
// The positive-root action on it is exactly zero, so only the two emitted
// adjoint colours are raised in the inherited old-dual Casimir recurrence.
#define main literal_main
#include "matter_old_evaluator.cpp"
#undef main

using Mark=array<int,2>;
map<Pair,QQ> tensor;
W lambda;
map<int,map<Four,Five>> fact_memo;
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
 load(b);return memo.emplace(s,high(b.scalar,s,b.ns)).first->second;
}
Five fact_eval(Block& b,Pair s,Mark m){
 W beta=wt(s),delta=b.label+beta;
 Five out{};
 if(!active(b)||lambda+w[m[0]]+w[m[1]]!=minusw(beta)||
    ht(delta)<0||(ht(delta)==0&&delta!=W{}))return out;
 Four key{s[0],s[1],M(m[0]),M(m[1])};
 auto& memo=fact_memo[b.off];
 auto it=memo.find(key);if(it!=memo.end())return it->second;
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
 memo.emplace(key,out);return out;
}
Five fact_old(Pair s,Mark m){
 Five out{};
 if(wt(s)+lambda+w[m[0]]+w[m[1]]!=W{})return out;
 for(auto& b:blocks)plus5(out,fact_eval(b,s,m),1);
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
 string mode;size_t n=0;
 while(cin>>mode){
   M x,y;int a,b;cin>>x>>y>>a>>b;
   assert(cin&&pop(x)==3&&pop(y)==3&&((x|y)>>52)==0);
   assert(a>=0&&a<52&&b>=0&&b<52);
   if(mode=="F")print(fact_old({x,y},{a,b}));
   else{assert(mode=="M");print(fact_matter(a,b,{x,y}));}
   n++;
 }
 assert(cin.eof());size_t nm=0,ng=0;
 for(auto&[i,m]:fact_memo)nm+=m.size();
 for(auto&[i,m]:ghost_memo)ng+=m.size();
 cerr<<"FACTOR_QUERIES "<<n<<" MEMO "<<nm<<" GHOST_BASE "<<ng<<"\n";
}
