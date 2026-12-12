// Independent PRV and same-species bracket audit, over the integers.
// The action is rebuilt by replacing list elements and sorting each word.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <map>
#include <string>
#include <unordered_map>
#include <vector>
#include <gmpxx.h>
#ifdef NDEBUG
#error Assertions are required.
#endif
using namespace std;
using Mask=uint64_t;
using Z=mpz_class;
using Q=mpq_class;
using Label=array<int,4>;
using T=unordered_map<Mask,vector<Z>>;
using Bundle=map<Mask,vector<Q>>;
constexpr Mask lower=(Mask(1)<<52)-1;
Label weight[52];
int simple[4];
vector<pair<int,int>> brackets[52][52];
Label label(string s){
  assert(s.size()==4);Label a;
  for(int i=0;i<4;++i){assert(isdigit(s[i]));a[i]=s[i]-'0';}
  return a;
}
void init(){
  ifstream in("colour.dat");
  int x;for(int& i:simple)in>>i;for(int i=0;i<4;++i)in>>x;
  for(auto& a:weight)for(auto& i:a)in>>i;
  for(auto& row:brackets)for(auto& b:row){
    int n;in>>n;
    for(int k=0;k<n;++k){int i,v;in>>i>>v;b.push_back({i,v});}
    in>>x>>x;
  }
  assert(in);
}
void add(vector<Z>& y,const vector<Z>& x,int d){
  if(y.empty())y.resize(x.size());
  assert(y.size()==x.size());
  for(size_t i=0;i<x.size();++i){
    if(d>0)mpz_addmul_ui(y[i].get_mpz_t(),x[i].get_mpz_t(),d);
    else mpz_submul_ui(y[i].get_mpz_t(),x[i].get_mpz_t(),-d);
  }
}
vector<int> listword(Mask m){
  vector<int> word;
  for(int i=0;i<52;++i)if((m>>i)&1)word.push_back(i);
  return word;
}
void reduce(T& x){
  for(auto it=x.begin();it!=x.end();){
    if(all_of(it->second.begin(),it->second.end(),[](const Z& z){return z==0;}))
      it=x.erase(it);
    else ++it;
  }
}
T act(int root,const T& x,bool marked){
  T y;
  for(const auto& [key,r]:x){
    auto a=listword(key);
    int b=int(key>>52);
    if(marked)for(auto [c,d]:brackets[root][b])add(y[(key&lower)|(Mask(c)<<52)],r,d);
    for(size_t i=0;i<a.size();++i)for(auto [c,d]:brackets[root][a[i]]){
      auto v=a;v[i]=c;
      for(size_t j=1;j<v.size();++j)for(size_t k=j;k&&v[k]<v[k-1];--k){
        swap(v[k],v[k-1]);d=-d;
      }
      if(adjacent_find(v.begin(),v.end())!=v.end())continue;
      Mask m=Mask(b)<<52;
      for(auto u:v)m|=Mask(1)<<u;
      add(y[m],r,d);
    }
  }
  reduce(y);return y;
}
void check_bracket(const T& x){
  T y;
  for(const auto& [m,r]:x){
    auto v=listword(m);
    for(int i=0;i<5;++i)for(int j=i+1;j<5;++j)for(auto [c,d]:brackets[v[i]][v[j]]){
      Mask k=(m-(Mask(1)<<v[i])-(Mask(1)<<v[j]))|(Mask(c)<<52);
      add(y[k],r,((i+j)%2?1:-1)*d);
    }
  }
  reduce(y);assert(y.empty());
}
uint64_t files,words;
void test(const string& path,Label mu,bool ghost,bool marked){
  const Label branch[]={label("0000"),label("0002"),label("0100"),label("2000"),label("0020")};
  ifstream in(path);int n;in>>n;assert(in&&n>=0);string line;getline(in,line);
  map<int,Bundle> bundles;
  for(int i=0;i<n;++i){
    getline(in,line);istringstream s(line);Mask m;s>>m;assert(s);
    int h=m>>60;assert(h<5&&(!ghost||!h));
    m&=(Mask(1)<<60)-1;
    assert((m>>52)<52&&(marked||(m>>52)==0));
    auto& row=bundles[h][m];assert(row.empty());
    Q x;while(s>>x)row.push_back(x);
    assert(s.eof()&&!row.empty());
  }
  for(auto& [h,data]:bundles){
    Label a=ghost?label("0021"):branch[h];
    Z den=1;
    for(const auto& [m,row]:data)for(const auto& v:row)
      mpz_lcm(den.get_mpz_t(),den.get_mpz_t(),v.get_den().get_mpz_t());
    T x;
    for(const auto& [m,row]:data){
      auto indices=listword(m);assert(indices.size()==(ghost?5:marked?2:3));
      if(marked)indices.push_back(int(m>>52));
      for(int j=0;j<4;++j){
        int total=a[j];
        for(int k:indices)total+=weight[k][j];
        assert(total==mu[j]);
      }
      for(const auto& v:row)x[m].push_back((den/v.get_den())*v.get_num());
    }
    if(ghost)check_bracket(x);
    for(int j=0;j<4;++j){
      T y=act(simple[j],x,marked);
      for(int k=0;k<a[j];++k)y=act(simple[j],y,marked);
      assert(y.empty());
    }
  }
  ++files;words+=n;
}
int main(){
  init();
  for(string dir:{"qx","qy"}){
    files=words=0;
    vector<string> names;
    for(const auto& f:filesystem::directory_iterator(dir)){
      auto s=f.path().filename().string();
      if(s.find(".done")==string::npos)names.push_back(s);
    }
    sort(names.begin(),names.end());
    for(auto& s:names){
      if(s.size()!=4)assert(s.size()==9&&s[4]=='_');
      test(dir+"/"+s,label(s.substr(s.size()-4)),dir=="qy",dir=="qx"&&s.size()>4);
    }
    cout<<dir<<" highest_weight_files "<<files<<" words "<<words<<endl;
  }
}
