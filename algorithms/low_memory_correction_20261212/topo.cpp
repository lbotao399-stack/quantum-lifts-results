#include<cstdint>
#include<cassert>
#include<cstdio>
#include<ctime>
#include<cstdlib>
#include<cmath>
#include<algorithm>
#include<unordered_map>
#include<vector>
#include<array>
#include<string>
#include<tuple>
#include<utility>
#include<sys/resource.h>
#include<immintrin.h>
using namespace std;
using U=unsigned char;
using V=double __attribute__((vector_size(64)));
constexpr int P=1000033;
constexpr int W=8;
inline V reduce(V x) { return x-__builtin_ia32_rndscalepd_mask(x*(1.0/P),0,x,255,4)*P; }
inline int mod(int64_t x){int y=x%P;return y<0?y+P:y;}
inline int read1(FILE* f){int v;assert(fread(&v,4,1,f)==1);return v;}
vector<int> ints(FILE* f,int n){vector<int> x(n);assert((int)fread(x.data(),4,n,f)==n);return x;}
int kind(int id){int x=id-1;return 8*__builtin_popcount(x%8)+x/8%5+x/40;}
int odd(int k){return 1-((k/8)&1);}
int choose(int n,int k){int a=1;for(int j=0;j<k;j++)a=a*(n-j)/(j+1);return a;}
struct Rec{int i,c;char q[16];};
struct Term{int i,c,j;};
struct Bucket{vector<Term> t;};
int N,A,M,K,D,R,F,C,Q,T,cols,maxrows;
vector<int> types,rows,assignments,h,dual;
vector<V> frame[256];int loc[256];
vector<vector<pair<int,double>>> sparse;
int nmask[12];
struct Cut{int i,j,z;};
vector<Cut> wedge[12][12];
vector<int> masks[12];
void load(string path){
 FILE* f=fopen((path+".raw").c_str(),"rb");assert(f);
 N=read1(f);A=read1(f);M=read1(f);K=read1(f);D=read1(f);R=read1(f);F=read1(f);C=read1(f);
 types=ints(f,N);rows=ints(f,C);assignments=ints(f,F*N);h=ints(f,F*R);dual=ints(f,F*R);
 for(int d=0;d<=D;d++) {
  auto rec=[&](auto&& self,int i,int m,int left)->void {
   if(!left){masks[d].push_back(m);return;}
   for(int j=i;j<=K-left;j++)self(self,j+1,m|(1<<j),left-1);
  };
  rec(rec,0,0,d);nmask[d]=masks[d].size();
 }
 for(int a=0;a<=D;a++)for(int b=0;a+b<=D;b++)
 for(int s:masks[a+b])for(int i=0;i<nmask[a];i++) {
  int u=masks[a][i];if((s&u)!=u)continue;
  int v=s^u;int j=find(masks[b].begin(),masks[b].end(),v)-masks[b].begin();
  assert(j<nmask[b]); int sign=0;
  for(int t=u;t;t&=t-1)sign+=__builtin_popcount(v&((t&-t)-1));
  wedge[a][b].push_back({i,j,(sign%2?-1:1)});
 }
 Q=nmask[D];cols=Q*M;T=(M+W-1)/W;
 for(int a=0;a<A;a++){
  int id=read1(f),len=read1(f);auto val=ints(f,len*M);frame[id].resize(T*len);
  for(int j=0;j<len;j++)for(int m=0;m<M;m++)frame[id][(m/W)*len+j][m%W]=val[j*M+m];
 }
 fclose(f);
 sparse.resize(F);
 for(int j=0;j<F;j++)for(int a=0;a<R;a++)if(h[j*R+a])sparse[j].emplace_back(a,h[j*R+a]);
}
unordered_map<string,Bucket> groups;
void group(string path){
 vector<int> ids(77640,-1);for(int i=0;i<C;i++)ids[rows[i]]=i;
 unordered_map<string,int> index;
 for(int f=0;f<F;f++){string x;for(int i=0;i<N;i++)x+=char(assignments[f*N+i]);index[x]=f;}
 FILE* f=fopen((path+".src").c_str(),"rb");assert(f);Rec r;
 while(fread(&r,sizeof(r),1,f)==1) {
  int i=0,sgn=1,nt=0;
  struct Tr{string s,w;int p;};array<Tr,6> v;
  while(r.q[i]){
   string t,l;int par=0;
   while(r.q[i]){int id=(U)r.q[i++],k=kind(id);t+=char(k);l+=char(id);par+=odd(k);}
   i++;
   int best=0;string seq=t;
   for(int j=1;j<int(t.size());j++){string u=t.substr(j)+t.substr(0,j);if(u<seq){best=j;seq=u;}}
   if(!(par%2))for(int j=0;j<best;j++)if(odd(t[j]))sgn=-sgn;
   Tr tr{seq,l.substr(best)+l.substr(0,best),par%2};
   int b=nt++;while(b&&v[b-1].s>seq){if(tr.p&&v[b-1].p)sgn=-sgn;v[b]=move(v[b-1]);b--;}
   v[b]=move(tr);
  }
  string s,flat;int slots[32]={};for(int j=0;j<N;j++)if(!j||types[j]!=types[j-1])slots[types[j]]=j;
  flat.resize(N);
  for(int j=0;j<nt;j++) {
   s+=v[j].s;s+=char(63);
   for(U id:v[j].w){int k=kind(id);flat[slots[k]++]=id;}
  }
  int slot=index.at(flat); assert(ids[r.i]>=0);
  if(!sparse[slot].empty())groups[s].t.push_back({ids[r.i],r.c*sgn,slot});
 }
 fclose(f);
}
struct Node{int ao,bo,co,a,b,d,op;};
struct Ref{int off,d;};
struct Graph{
 vector<Node> ops,top;
 vector<int> leaf;
 int used=0;
 unordered_map<string,Ref> known;
 Ref atom(int id){
  if(loc[id]<0){loc[id]=used;used+=9*nmask[odd(kind(id))];leaf.push_back(id);}
  return {loc[id],odd(kind(id))};
 }
 Ref join(Ref a,Ref b,int op,bool finish=false){
  int d=a.d+b.d;
  int off=finish?-1:used;
  if(!finish)used+=(op==0?9:1)*nmask[d];
  Node w{a.off,b.off,off,a.d,b.d,d,op};(finish?top:ops).push_back(w);return {off,d};
 }
 Ref piece(const string& s,bool trace,bool finish=false){
  if(s.size()==1)return atom((U)s[0]);
  string key=s;if(trace)key+=char(0);
  if(!finish){
   auto it=known.find(key);if(it!=known.end())return it->second;
  }
  int m=(int)s.size()/2;
  auto left=piece(s.substr(0,m),false),right=piece(s.substr(m),false);
  auto x=join(left,right,trace?1:0,finish);
  if(!finish)known.emplace(key,x);return x;
 }
 vector<int> assignment;
 void setup(const string& pat){
  fill(loc,loc+256,-1);
  int slots[32]={};for(int j=0;j<N;j++)if(!j||types[j]!=types[j-1])slots[types[j]]=j;
  vector<vector<int>> pos;vector<int> seq;
  for(U c:pat){if(c!=63)seq.push_back(slots[c]++);else {pos.push_back(seq);seq.clear();}}
  for(int j=0;j<F;j++)if(!sparse[j].empty()){
   assignment.push_back(j);
   Ref prior;
   for(int u=0;u<int(pos.size());u++) {
    string s;for(int i:pos[u])s+=char(assignments[j*N+i]);
    Ref v=piece(s,true,pos.size()==1);
    prior=u?join(prior,v,2,u+1==int(pos.size())):v;
   }
  }
  assert(assignment.size()==top.size());
 }
};
template<int op> inline void compute(const Node& node, V* buff, V* out) {
 int a=node.a,b=node.b,c=node.d;const auto& w=wedge[a][b];int n=nmask[c],s=w.size()/n;
 V* x=buff+node.ao;V* y=buff+node.bo;
 if(op==0) {
  constexpr int m=9;
  for(int k=0;k<n;k++){
   V* o=out+9*k;
   V acc[9]={};
   for(int z=0;z<s;z++) {
    auto pair=w[k*s+z];
    V* l=x+9*pair.i;V* r=y+9*pair.j;
    if(pair.z>0) {
     for(int i=0;i<3;i++)for(int j=0;j<3;j++)acc[3*i+j]+=(l[i*3]*r[j]+l[i*3+1]*r[j+3])+l[i*3+2]*r[j+6];
    } else {
     for(int i=0;i<3;i++)for(int j=0;j<3;j++)acc[3*i+j]-=(l[i*3]*r[j]+l[i*3+1]*r[j+3])+l[i*3+2]*r[j+6];
    }
   }
   for(int i=0;i<m;i++)o[i]=reduce(acc[i]);
  }
 } else {
  for(int k=0;k<n;k++){
   V acc{};
   for(int z=0;z<s;z++){
    auto pair=w[k*s+z];V val{};
    if(op==1) {
     V* l=x+9*pair.i;V* r=y+9*pair.j;
     for(int i=0;i<3;i++)for(int j=0;j<3;j++)val+=l[3*i+j]*r[3*j+i];
    }else val=x[pair.i]*y[pair.j];
    if(pair.z>0)acc+=val;else acc-=val;
   }
   out[k]=reduce(acc);
  }
 }
}
inline void run(const Node& n,V* buffer,V* out){
 if(n.op==0)compute<0>(n,buffer,out);
 else if(n.op==1)compute<1>(n,buffer,out);else compute<2>(n,buffer,out);
}
vector<V> mem,projected;
void evaluate(const Graph& g,int tile){
 if(mem.size()<(size_t)g.used)mem.resize(g.used);
 projected.resize(R*Q);
 fill(projected.begin(),projected.end(),V{});
 for(int id:g.leaf){
  int n=nmask[odd(kind(id))]*9;
  copy_n(frame[id].begin()+n*tile,n,mem.begin()+loc[id]);
 }
 for(auto& q:g.ops)run(q,mem.data(),mem.data()+q.co);
 V tmp[128];
 for(int j=0;j<int(g.top.size());j++){
  auto& node=g.top[j];run(node,mem.data(),tmp);
  for(auto [idx,c]:sparse[g.assignment[j]]){
   V* u=projected.data()+idx*Q;
   if(c==1)for(int k=0;k<Q;k++)u[k]+=tmp[k];
   else if(c==-1)for(int k=0;k<Q;k++)u[k]-=tmp[k];
   else for(int k=0;k<Q;k++)u[k]+=tmp[k]*c;
  }
 }
 for(auto& v:projected)v=reduce(v);
}
int main(int argc,char**argv) {
 string path=argv[1];load(path);group(path);
 assert(argc==3);int wanted=atoi(argv[2]);assert(0<=wanted&&wanted<=cols);
 int limit=0;int stop=(wanted+W*Q-1)/(W*Q);
 cols=wanted;
 int stride=stop*W*Q;
 printf("R=%d F=%d cols=%d rows=%d groups=%zu\n",R,F,cols,C,groups.size());
 auto t0=clock();
 int gi=0;long long nops=0,nterms=0;
 vector<int> out((size_t)C*stride);
 for(auto& [pat,grp]:groups){
  Graph g;g.setup(pat);
  nops+=g.ops.size()+g.top.size();nterms+=grp.t.size();
  vector<int> active;unordered_map<int,int> ix;
  for(auto& term:grp.t)if(!ix.count(term.i)){ix[term.i]=active.size();active.push_back(term.i);}
  vector<double> coeff(active.size()*R,0.);
  int quantum_index=0;
  for(auto& term:grp.t){
   // Each residue product has absolute value <= 500016 * 1000032.
   // Break long source records before any double sum approaches 2^53.
   if((++quantum_index & 4095)==0) {
    auto* last=coeff.data();
    for(size_t h=0;h<coeff.size();h++)last[h]-=nearbyint(last[h]/P)*P;
   }
   auto* dst=coeff.data()+ix[term.i]*R;
   for(int s=0;s<R;s++)dst[s]+=double(dual[term.j*R+s])*term.c;
  }
  for(auto& v:coeff)v-=nearbyint(v/P)*P;
  for(int t=0;t<stop;t++){
   evaluate(g,t);
   for(int j=0;j<int(active.size());j++){
    V acc[128]={};auto* coef=coeff.data()+j*R;
    for(int s=0;s<R;s++){
     V* src=projected.data()+s*Q;
     for(int k=0;k<Q;k++)acc[k]+=coef[s]*src[k];
    }
    int* dst=out.data()+size_t(active[j])*stride+t*W*Q;
    for(int k=0;k<Q;k++){
     V v=reduce(acc[k]);
     for(int u=0;u<W;u++)dst[k*W+u]+=int(v[u]);
    }
   }
  }
  gi++;
  if(gi%3000==0)for(auto& i:out)i%=P;
  if(limit>0&&gi>=limit)break;
 }
 printf("done %d ops=%lld terms=%lld mem %zu peak CPU %.3f\n",gi,nops,nterms,mem.size()*64,double(clock()-t0)/CLOCKS_PER_SEC);
 if(gi==(int)groups.size()){
  FILE* f=fopen((path+".values").c_str(),"wb");vector<int> tmp(cols);
  for(int j=0;j<C;j++){
   for(int i=0;i<cols;i++)tmp[i]=mod(out[(size_t)j*stride+((i/Q)/W*Q+i%Q)*W+(i/Q)%W]);
   assert((int)fwrite(tmp.data(),4,cols,f)==cols);
  }
  assert(fclose(f)==0);
 }
 rusage u{};getrusage(RUSAGE_SELF,&u);printf("RSS %ld\n",u.ru_maxrss);
}
