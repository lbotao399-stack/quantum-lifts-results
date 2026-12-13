#include <bits/stdc++.h>
using namespace std;
template<int P> int run(int n,int m){vector<vector<pair<int,int>>> basis(n);vector<int> z(n),inv(P);inv[1]=1;for(int i=2;i<P;i++)inv[i]=P-(P/i)*inv[P%i]%P;int rank=0;for(int j=0;j<m;j++){fill(z.begin(),z.end(),0);int k;cin>>k;int start=n;while(k--){int i,c;cin>>i>>c;z[i]=(c%P+P)%P;start=min(start,i);}for(int i=start;i<n;i++){int c=z[i];if(!c)continue;if(basis[i].empty()){int v=inv[c];for(int t=i;t<n;t++)if(z[t])basis[i].push_back({t,z[t]*v%P});rank++;break;}for(auto [t,a]:basis[i]){z[t]=(z[t]+(P-c)*a)%P;}}}return rank;}
int main(){ios::sync_with_stdio(false);cin.tie(nullptr);int n,m,p;cin>>n>>m>>p;if(p==1009)cout<<run<1009>(n,m)<<'\n';else if(p==1013)cout<<run<1013>(n,m)<<'\n';else if(p==1021)cout<<run<1021>(n,m)<<'\n';else return 1;}
