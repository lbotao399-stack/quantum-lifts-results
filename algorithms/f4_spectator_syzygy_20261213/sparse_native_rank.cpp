// Independent direct sparse modular rank on EVERY original row.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <vector>
using namespace std;
using I=int64_t;
using Row=map<int,I>;
I mod,p;
I powmod(I a,I n){I r=1;for(;n;n>>=1,a=a*a%p)if(n&1)r=r*a%p;return r;}
int main(){
 int nr,nc;cin>>nr>>nc>>p;assert(cin&&p>2&&p<1000000000);
 vector<Row> rows(nr);
 for(auto &r:rows){int n;cin>>n;for(int i=0;i<n;++i){int j;I x;cin>>j>>x;assert(cin&&j>=0&&j<nc&&x>=0&&x<p);if(x)assert(r.emplace(j,x).second);}}
 stable_sort(rows.begin(),rows.end(),[](const Row&a,const Row&b){return a.size()<b.size();});
 vector<Row> piv(nc);int rank=0;I ops=0;
 for(auto&r:rows)while(!r.empty()){
   int j=r.begin()->first;I x=r.begin()->second;
   if(piv[j].empty()){I u=powmod(x,p-2);assert(u*x%p==1);for(auto&[k,y]:r)y=y*u%p;piv[j]=move(r);++rank;break;}
   for(auto[k,y]:piv[j]){auto it=r.find(k);I z=((it==r.end()?0:it->second)-x*y%p+p)%p;if(z){if(it==r.end())r.emplace(k,z);else it->second=z;}else if(it!=r.end())r.erase(it);}
   ++ops;
 }
 cout<<rank<<" "<<ops<<"\n";
}
