// Independent audit. This file shares no code with the row-space solver.
// Rebuild weighted integer Gram matrices on ALL raw extremal coordinates.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>
#include <gmpxx.h>
#ifdef NDEBUG
#error Assertions are required for this proof.
#endif
using namespace std;
using Z=mpz_class;
using Q=mpq_class;
using Matrix=vector<vector<Z>>;
Matrix zeros(size_t n,size_t m){return Matrix(n,vector<Z>(m));}
void muladd(Z& target,const Z& a,const Z& b){
  if(a!=0 && b!=0)mpz_addmul(target.get_mpz_t(),a.get_mpz_t(),b.get_mpz_t());
}
Matrix times(const Matrix& a,const Matrix& b){
  assert(a[0].size()==b.size());auto z=zeros(a.size(),b[0].size());
  for(size_t i=0;i<a.size();++i)for(size_t j=0;j<b.size();++j)if(a[i][j]!=0)
    for(size_t k=0;k<b[j].size();++k)muladd(z[i][k],a[i][j],b[j][k]);
  return z;
}
int fieldrank(const Matrix& a,int64_t p){
  int n=a.size(),m=a[0].size(),r=0;
  vector<vector<int64_t>> b(n,vector<int64_t>(m));
  for(int i=0;i<n;++i)for(int j=0;j<m;++j)b[i][j]=mpz_fdiv_ui(a[i][j].get_mpz_t(),p);
  for(int j=0;j<m&&r<n;++j){
    int i=r;while(i<n&&!b[i][j])++i;
    if(i==n)continue;
    swap(b[r],b[i]);
    for(i=r+1;i<n;++i)if(b[i][j]){
      int64_t x=b[i][j];
      for(int k=j;k<m;++k)b[i][k]=(b[i][k]*b[r][j]-b[r][k]*x)%p;
    }
    ++r;
  }
  return r;
}
int qrank(const Matrix& a){
  int n=a.size(),m=a[0].size(),r=0;
  vector<vector<Q>> b(n,vector<Q>(m));
  for(int i=0;i<n;++i)for(int j=0;j<m;++j)b[i][j]=a[i][j];
  for(int j=0;j<m&&r<n;++j){
    int i=r;while(i<n&&b[i][j]==0)++i;
    if(i==n)continue;
    swap(b[r],b[i]);
    for(i=r+1;i<n;++i)if(b[i][j]!=0){
      Q x=b[i][j]/b[r][j];
      for(int k=j;k<m;++k)b[i][k]-=x*b[r][k];
    }
    ++r;
  }
  return r;
}
using Row=vector<pair<int,Q>>;
using Rows=map<uint64_t,Row>;
int ingest(const string& name,Rows& rows,int off,bool restricted=false){
  ifstream in(name);int n;in>>n;assert(in&&n>=0);
  string line;getline(in,line);int width=0;
  for(int i=0;i<n;++i){
    getline(in,line);istringstream r(line);uint64_t key;r>>key;assert(r);
    if(restricted&&(key>>60)>=4)continue;
    auto& row=rows[key];assert(row.empty()||row.back().first<off);
    Q x;int k=0;
    while(r>>x){if(x!=0)row.emplace_back(off+k,x);++k;}
    assert(r.eof()&&k>0&&(!width||k==width));width=k;
  }
  return width;
}
pair<Matrix,Matrix> gram(const Rows& rows,int n,bool flag){
  auto a=zeros(n,n),b=zeros(n,n);
  for(const auto& [key,row]:rows){
    Z l=1;
    for(const auto& [i,x]:row)mpz_lcm(l.get_mpz_t(),l.get_mpz_t(),x.get_den().get_mpz_t());
    vector<pair<int,Z>> z;z.reserve(row.size());
    for(const auto& [i,x]:row)z.emplace_back(i,(l/x.get_den())*x.get_num());
    for(const auto& [i,x]:z)for(const auto& [j,y]:z){
      muladd(a[i][j],x,y);
      if(flag&&(key>>60)<4)muladd(b[i][j],x,y);
    }
  }
  return {a,b};
}
struct Block{string name;int x,y,start;};
struct Term{int col,x,y;};
int main(){
  constexpr int n=239;
  auto d=zeros(n,n),w=zeros(n,n),k=zeros(n,n),v=zeros(n,5);
  ifstream kernel("kernel.txt");
  for(auto& row:v)for(Z& x:row){kernel>>x;assert(kernel);}
  vector<Block> blocks;int offset=0,sum=0,exactK=0;
  map<string,vector<Block>> channels;
  ifstream inventory("full.txt");string name;int x,y,acc;
  while(inventory>>name>>y>>x>>acc){
    ++sum;if(!y)continue;
    Block b{name,x,y,offset};blocks.push_back(b);
    Rows h;ingest("qx/"+name,h,0,true);
    Matrix g=gram(h,x,false).first;
    exactK+=qrank(g)*y;
    for(int i=0;i<x;++i)for(int j=0;j<x;++j)for(int t=0;t<y;++t)
      k[offset+i*y+t][offset+j*y+t]=g[i][j];
    offset+=x*y;assert(offset==acc);
    for(const auto& f:filesystem::directory_iterator("qx")){
      string s=f.path().filename().string();if(s.substr(0,5)!=name+"_")continue;
      channels[s.substr(5)].push_back(b);
    }
  }
  assert(sum==53&&blocks.size()==35&&offset==n&&exactK==152);
  uint64_t num=0,weak=0;int active=0;
  for(const auto& [mu,cases]:channels){
    Rows X,Y;vector<Term> terms;int nx=0,ny=0;
    for(const auto& a:cases){
      string s=a.name+"_"+mu;
      int u=ingest("qx/"+s,X,nx),t=ingest("qy/"+s,Y,ny);
      assert(u%a.x==0&&t%a.y==0);
      if(u&&t){
        assert(u/a.x==t/a.y);
        for(int r=0;r<u/a.x;++r)for(int i=0;i<a.x;++i)for(int j=0;j<a.y;++j)
          terms.push_back({a.start+i*a.y+j,nx+r*a.x+i,ny+r*a.y+j});
      }
      nx+=u;ny+=t;
    }
    if(terms.empty())continue;
    ++active;
    auto [gx,gw]=gram(X,nx,true);auto gy=gram(Y,ny,false).first;
    num+=X.size()*Y.size();
    for(const auto& [key,row]:X)if((key>>60)<4)weak+=Y.size();
    for(const auto& a:terms)for(const auto& b:terms){
      muladd(d[a.col][b.col],gx[a.x][b.x],gy[a.y][b.y]);
      muladd(w[a.col][b.col],gw[a.x][b.x],gy[a.y][b.y]);
    }
    cerr<<mu<<" "<<terms.size()<<" "<<X.size()<<" "<<Y.size()<<endl;
  }
  auto dv=times(d,v);
  for(auto& row:dv)for(auto& x:row)assert(x==0);
  auto kv=times(k,v);
  cout<<"active_outputs "<<active<<" full_row_pairs "<<num<<" spectator_row_pairs "<<weak<<endl;
  cout<<"integer_gram_times_kernel 0 rational_rank_k "<<exactK<<endl;
  cout<<"prime rank_D rank_W rank_k rank_kK rank_K"<<endl;
  for(int p:{1000003,1000033}){
    int rd=fieldrank(d,p),rw=fieldrank(w,p),rk=fieldrank(k,p),rr=fieldrank(kv,p),rv=fieldrank(v,p);
    cout<<p<<" "<<rd<<" "<<rw<<" "<<rk<<" "<<rr<<" "<<rv<<endl;
    assert(rd==234&&rw==149&&rk==152&&rr==3&&rv==5);
  }
}
