// Full literal Ward kernel modulo a prime. Every native column is kept.
// Early termination uses only the already certified rational rank upper bound;
// the calling exact checker tests ALL original rows, including the unused tail.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <vector>
using namespace std;
using I=int64_t; using Row=map<int,I>;
I p;
I power(I a,I n){I r=1;for(;n;n>>=1,a=a*a%p)if(n&1)r=r*a%p;return r;}
int main(){
 int nr,nc,target;cin>>nr>>nc>>target>>p;
 assert(cin&&0<=target&&target<=nc&&p>2&&p<1000000000);
 vector<Row> rows(nr);
 for(auto&r:rows){int n;cin>>n;for(int k=0;k<n;++k){int j;I x;cin>>j>>x;
   assert(cin&&0<=j&&j<nc&&0<=x&&x<p);if(x)assert(r.emplace(j,x).second);}}
 stable_sort(rows.begin(),rows.end(),[](const Row&a,const Row&b){return a.size()<b.size();});
 vector<Row> piv(nc);int rank=0,processed=0;I ops=0;
 for(auto&r:rows){
   if(rank==target)break;
   ++processed;
   while(!r.empty()){
     int j=r.begin()->first;I x=r.begin()->second;
     if(piv[j].empty()){
       I u=power(x,p-2);assert(u*x%p==1);
       for(auto&[k,y]:r)y=y*u%p;
       piv[j]=move(r);++rank;break;
     }
     for(auto[k,y]:piv[j]){
       auto it=r.find(k);I z=((it==r.end()?0:it->second)-x*y%p+p)%p;
       if(z){if(it==r.end())r.emplace(k,z);else it->second=z;}
       else if(it!=r.end())r.erase(it);
     }
     ++ops;
   }
   if(processed%2000==0)cerr<<"WARD_MOD "<<p<<" "<<processed<<" "<<rank<<" "<<ops<<"\n";
 }
 cout<<rank<<" "<<processed<<" "<<ops<<"\n";
 if(rank!=target)return 0;
 vector<int> free;
 for(int j=0;j<nc;j++)if(piv[j].empty())free.push_back(j);
 int s=free.size();vector<vector<I>> W(nc,vector<I>(s));
 for(int k=0;k<s;k++)W[free[k]][k]=1;
 for(int j=nc-1;j>=0;j--)if(!piv[j].empty())
   for(auto[k,v]:piv[j])if(k!=j){assert(k>j);for(int l=0;l<s;l++)
      W[j][l]=(W[j][l]-v*W[k][l]%p+p)%p;}
 for(int j:free)cout<<j<<" ";cout<<"\n";
 for(auto&r:W){for(I v:r)cout<<v<<" ";cout<<"\n";}
}
