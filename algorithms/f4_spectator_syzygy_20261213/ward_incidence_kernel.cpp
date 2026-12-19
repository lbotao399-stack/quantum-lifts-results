// All native rows, sparse incidence elimination over a prime; full kernel.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <queue>
#include <set>
#include <vector>
using namespace std;
using I=uint64_t; using E=pair<int,uint32_t>; using R=vector<E>;
I power(I a,I n,I p){I r=1;for(;n;n>>=1,a=a*a%p)if(n&1)r=r*a%p;return r;}
int main(){
 ios::sync_with_stdio(false);cin.tie(nullptr);
 int nr,nc,target;I p;cin>>nr>>nc>>target>>p;assert(cin&&nr>=0&&0<=target&&target<=nc&&p>2&&p<1000000000);
 vector<R> rows(nr),piv(nc);vector<set<int>> inc(nc);vector<int> order;
 using P=pair<int,int>;priority_queue<P,vector<P>,greater<P>> heap;
 int live=0;I updates=0,peak=0;
 for(int i=0;i<nr;i++){int n,last=-1;cin>>n;assert(cin&&n>=0);R&r=rows[i];r.reserve(n);while(n--){int j;I x;cin>>j>>x;assert(cin&&last<j&&j<nc&&x<p);last=j;if(x){r.emplace_back(j,x);inc[j].insert(i);}}if(!r.empty()){heap.emplace(r.size(),i);++live;peak=max(peak,I(r.size()));}}
 while(live){
  while(!heap.empty()&&(rows[heap.top().second].empty()||int(rows[heap.top().second].size())!=heap.top().first))heap.pop();
  assert(!heap.empty());int i=heap.top().second;heap.pop();R r;swap(r,rows[i]);--live;
  int j=-1;I coef=0;for(auto[k,x]:r)if(j<0||inc[k].size()<inc[j].size()||(inc[k].size()==inc[j].size()&&k<j)){j=k;coef=x;}
  assert(j>=0&&piv[j].empty());I inv=power(coef,p-2,p);assert(inv*coef%p==1);
  for(auto&[k,x]:r){x=x*inv%p;assert(inc[k].erase(i)==1);}order.push_back(j);
  while(!inc[j].empty()){
   int a=*inc[j].begin();R&z=rows[a];auto it=lower_bound(z.begin(),z.end(),E(j,0));assert(it!=z.end()&&it->first==j);I u=it->second;
   R out;out.reserve(z.size()+r.size());size_t l=0,m=0;
   while(l<z.size()||m<r.size()){
    if(m==r.size()||(l<z.size()&&z[l].first<r[m].first)){out.push_back(z[l++]);continue;}
    if(l==z.size()||r[m].first<z[l].first){auto[k,x]=r[m++];I v=p-u*x%p;assert(v<p&&v);out.emplace_back(k,v);assert(inc[k].insert(a).second);continue;}
    auto[k,x]=z[l++];I v=(I(x)+p-u*r[m++].second%p)%p;if(v)out.emplace_back(k,v);else assert(inc[k].erase(a)==1);
   }
   size_t old=z.size();out.shrink_to_fit();z.swap(out);++updates;peak=max(peak,I(z.size()));if(z.empty())--live;else if(z.size()!=old)heap.emplace(z.size(),a);
  }
  piv[j]=move(r);if(order.size()%5000==0)cerr<<"INCIDENCE_MOD "<<p<<" "<<order.size()<<" "<<live<<" "<<updates<<" "<<peak<<"\n";
  if(heap.size()>4ull*live+8192){decltype(heap) h;for(int a=0;a<nr;a++)if(!rows[a].empty())h.emplace(rows[a].size(),a);assert(int(h.size())==live);heap.swap(h);}
 }
 cout<<order.size()<<" "<<nr<<" "<<updates<<"\n";if(int(order.size())!=target)return 0;
 vector<int> free;for(int j=0;j<nc;j++)if(piv[j].empty())free.push_back(j);int s=free.size();
 vector<vector<uint32_t>> W(nc,vector<uint32_t>(s));vector<bool> done(nc);for(int k=0;k<s;k++){W[free[k]][k]=1;done[free[k]]=true;}
 for(auto it=order.rbegin();it!=order.rend();++it){int j=*it;for(auto[k,x]:piv[j])if(k!=j){assert(done[k]);for(int l=0;l<s;l++)W[j][l]=(I(W[j][l])+p-I(x)*W[k][l]%p)%p;}done[j]=true;R().swap(piv[j]);}
 for(int j:free)cout<<j<<" ";cout<<"\n";for(auto&r:W){for(I x:r)cout<<x<<" ";cout<<"\n";}
}
