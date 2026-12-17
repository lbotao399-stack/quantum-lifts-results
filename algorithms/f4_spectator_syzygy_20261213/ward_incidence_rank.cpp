// Independent modular rank of every original row, using integer arithmetic.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <queue>
#include <set>
#include <vector>
using namespace std;
using I=int64_t; using Row=map<int,I>;
I power(I a,I n,I p){I r=1;for(;n;n>>=1,a=a*a%p)if(n&1)r=r*a%p;return r;}
int main(){
 ios::sync_with_stdio(false);cin.tie(nullptr);
 int nr,nc;I p;cin>>nr>>nc>>p;assert(cin&&nr>=0&&nc>=0&&p>2&&p<1000000000);
 vector<Row> rows(nr);vector<set<int>> inc(nc);
 priority_queue<pair<int,int>,vector<pair<int,int>>,greater<pair<int,int>>> heap;
 int live=0;I updates=0,peak=0;for(int i=0;i<nr;++i){int k;cin>>k;assert(cin&&k>=0);while(k--){int j;I x;cin>>j>>x;assert(cin&&j>=0&&j<nc&&x>=0&&x<p);if(x){assert(rows[i].emplace(j,x).second);inc[j].insert(i);}}if(!rows[i].empty()){heap.push({(int)rows[i].size(),-i});++live;peak=max(peak,(I)rows[i].size());}}
 int rank=0;vector<bool> used(nc);
 while(live){
  while(!heap.empty()&&(rows[-heap.top().second].empty()||(int)rows[-heap.top().second].size()!=heap.top().first))heap.pop();
  assert(!heap.empty());int i=-heap.top().second;heap.pop();Row r=move(rows[i]);rows[i].clear();--live;
  int j=-1;for(auto [k,v]:r){assert(!used[k]);if(j<0||inc[k].size()<inc[j].size()||(inc[k].size()==inc[j].size()&&k>j))j=k;}
  assert(j>=0);used[j]=true;++rank;I u=power(r.at(j),p-2,p);assert(u*r.at(j)%p==1);for(auto &[k,v]:r){v=v*u%p;assert(inc[k].erase(i)==1);}
  while(!inc[j].empty()){
   int a=*inc[j].begin();Row &z=rows[a];int old=z.size();I coef=z.at(j);for(auto[k,v]:r){auto it=z.find(k);I x=((it==z.end()?0:it->second)-coef*v%p+p)%p;if(x){if(it==z.end()){z.emplace(k,x);assert(inc[k].insert(a).second);}else it->second=x;}else if(it!=z.end()){z.erase(it);assert(inc[k].erase(a)==1);}}
   assert(!z.count(j));++updates;peak=max(peak,(I)z.size());if(z.empty())--live;else if((int)z.size()!=old)heap.push({(int)z.size(),-a});
  }
  if(heap.size()>4ull*live+8192){decltype(heap) fresh;for(int a=0;a<nr;++a)if(!rows[a].empty())fresh.push({(int)rows[a].size(),-a});assert((int)fresh.size()==live);heap.swap(fresh);}
 }
 assert(rank<=min(nr,nc));cout<<rank<<" "<<updates<<" "<<peak<<"\n";
}
