#include "core.h"
// Modular dimension bound and residues for constructive seed recovery.
vector<Row> seed(W l,int i){
 auto&mon=weights[l+wl[i]];int n=mon.size();if(n==0)return {};Sp rows;
 vector<M>indices;
 Dict<sparse>mr;
 for(int j=0;j<n;j++){
   M v=mon[j];
   contraction(v,[&](M t,int x){mr[t].push_back({j,x});});
   for(int a=0;a<4;a++){
      S o;power(v,E[a],1-wl[i][a],1,o);
      for(auto[t,x]:o)if(x)mr[t|(M(1+a)<<60)].push_back({j,x});
   }
 }
 vector<pair<size_t,M>>sizes;
 for(auto&it:mr)sizes.push_back({it.second.size(),it.first});
 sort(sizes.begin(),sizes.end());for(auto[k,t]:sizes){rows.push_back(move(mr[t]));indices.push_back(t);}
 Elim T(n);T.setup(rows);
 for(int j=0;j<rows.size();j++)T.step(rows[j],indices[j]);
 cerr<<"seed "<<i<<" n="<<n<<" rows="<<rows.size()<<" ker="<<T.nullity()<<" t="<<clock()/1e6<<endl;
 auto tmp=T.kernel(); for(auto&v:rows)for(int j=0;j<T.nullity();j++){int64_t k=0;for(auto[a,x]:v)k+=(int64_t)x*tmp[a][j];assert(red(k)==0);}return tmp;
}
using Mat=vector<Row>;
using Tensor=Dict<Row>;
void row_ax(Row&z,const Row&x,int a,int n,int off=0){
 if(!z.size())z.resize(n);
 for(int k=0;k<x.size();k++){
   int64_t t=int64_t(x[k])*a+z[k+off];
   z[k+off]=abs(t)>1500000000?red(t):int(t);
 }
}
void modrow(Row&z,int b=1){
 for(auto&x:z)x=red((int64_t)b*x);
}
int leftdim;
array<Tensor,52> tower;
bool seen[52];
int columns=0;
// First-leg Casimir recurrence with the lowest four-ghost word fixed.
void fillup(int a){
  if(seen[a])return;
  if(den[a]<=0){seen[a]=1;return;}
  auto&x=tower[a];
  for(int r=0;r<24;r++){
   int e=pos[r],f=neg[r];for(auto[b,v]:Lie[f][a]){
     fillup(b);
     int factor=D[e][f]*v;
     for(auto&[m,row]:tower[b]){
      raising(m,e,[&](M u,int z){row_ax(x[u],row,z*factor,columns);});
     }
   }
  }
  int d=inv(den[a]);
  for(auto&it:x)modrow(it.second,d);
  seen[a]=1;
}
void buildtower(W l){
 Mat seeds[2]={seed(l,1),seed(l,2)};
 leftdim=seeds[0].size()?seeds[0].at(0).size():0;
 columns=leftdim+(seeds[1].size()?seeds[1].at(0).size():0);
 for(int a=0;a<52;a++){tower[a].clear();seen[a]=0;}
 for(int i=1;i<=2;i++){
   auto&mon=weights[l+wl[i]];auto a=__builtin_ctzll(low[i]^low[0]);
   assert(den[a]==0 && (low[i]^low[0])==bit(a));
   auto&z=tower[a];int s=sg(low[0],a);
   for(int j=0;j<mon.size();j++){
     if(!any_of(seeds[i-1][j].begin(),seeds[i-1][j].end(),[](int x){return x;}))continue;
     row_ax(z[mon[j]],seeds[i-1][j],s,columns,i==1?0:leftdim);
   }
 }
 for(int a=0;a<52;a++)fillup(a);
}
int dot(const Row&r,const Row&s){
 int64_t k=0;for(int j=0;j<r.size();j++)k+=(int64_t)r[j]*s[j];return red(k);
}
// Row reduction of mixed and spin equations on the two PRV spaces.
Mat compress(Tensor&rows,int add){
 Mat R;
 vector<int> piv;
 vector<M> order;for(auto&it:rows)order.push_back(it.first);sort(order.begin(),order.end());
 Row tmp;
 for(M m:order){
   auto&z=rows[m];modrow(z);
   if(!add && !any_of(z.begin(),z.end(),[](int x){return x;}))continue;
   if(R.size()>=columns-add)break;
   tmp=z;vector<int64_t>T(tmp.begin(),tmp.end());
   for(int j=0;j<R.size();j++){
       int x=red(T[piv[j]]);
       if(x)for(int l=0;l<columns;l++)T[l]-=int64_t(x)*R[j][l];
   }
   for(int l=0;l<columns;l++)tmp[l]=red(T[l]);int p=0;while(p<columns&&!tmp[p])p++;if(p==columns)continue;
   modrow(tmp,inv(tmp[p]));
   R.push_back(tmp);piv.push_back(p);
 }
 Mat K;
 set<int>used(piv.begin(),piv.end());
 for(int i=0;i<columns;i++)if(!used.count(i)){
   Row s(columns);s[i]=1;
   for(int j=(int)piv.size()-1;j>=0;j--)s[piv[j]]=red(-dot(R[j],s));
   K.push_back(s);
 }
 cerr<<" compressed "<<columns<<"->"<<K.size()<<" t="<<clock()/1e6<<endl;
 return K;
}
int calc(Type t){
 buildtower(t.wt);
 cerr<<"tower done cols="<<columns<<" t="<<clock()/1e6<<endl;
 Tensor r;
 for(int a=0;a<52;a++){
   for(auto&[m,x]:tower[a])for(auto[b,v]:du[a]){
       if(!(m&bit(b)))row_ax(r[(1ULL<<62)|(m|bit(b))],x,sg(m,b)*v,columns);
       FOR_MASK(m,c)for(auto[e,h]:Lie[b][c])row_ax(r[(M(e)<<52)|(m^bit(c))],x,sg(m,c)*v*h,columns);
   }
 }
 cerr<<"assembled "<<r.size()<<" rows t="<<clock()/1e6<<endl;
 auto K=compress(r,0);
 for(auto&[m,x]:r)for(auto&s:K)assert(dot(x,s)==0);
 string nm="seed"+to_string(P)+"/";
 for(auto a:t.wt)nm+=to_string(a);
 ofstream o(nm);assert(o);o<<K.size()<<endl;
 for(int a:{9,17}){
   for(auto&[m,x]:tower[a]){
      Row v;int ok=0;
      for(auto&s:K){v.push_back(dot(x,s));ok|=v.back();}
      if(ok){o<<a<<" "<<m;for(auto z:v)o<<" "<<z;o<<'\n';}
   }
 }
 return K.size();
}
int main(int argc,char**argv){
 if(argc>=4)P=atoi(argv[3]);
 init();wed(5,0,{},0);int tot=0;
 extra();assert(P>=1009&&P<=(1<<20));
 for(int r=atoi(argv[1]);r<=atoi(argv[2]);r++){
 auto&t=types[r]; for(int a:t.wt)cerr<<a;cerr<<endl;
 int k=calc(t);
 for(int a:t.wt)cout<<a;
 cout<<" "<<k<<" "<<t.copies<<" "<<(tot+=k*t.copies)<<endl;
 }
}

