#include <iostream>
#include <unordered_map>
#include <array>
#include <vector>
#include <cassert>
using namespace std;
using I=long long;using Ch=unordered_map<I,I>;using W=array<int,4>;
I pack(W a){I x=0;for(int i=3;i>=0;--i)x=x*256+a[i];return x;}
W unpack(I x){W a;for(int i=0;i<4;++i){I v=(x%256+256)%256;if(v>=128)v-=256;a[i]=v;x=(x-v)/256;}assert(x==0);return a;}
Ch mul(Ch const&a,Ch const&b){Ch c;for(auto [x,v]:a)for(auto[y,w]:b)c[x+y]+=v*w;return c;}
void accum(Ch& a,Ch const& b,I t){for(auto[x,v]:b)a[x]+=v*t;}
void out(char const* name, Ch const& a){cout<<name<<' '<<a.size()<<'\n';for(auto[x,v]:a)if(v){auto w=unpack(x);cout<<w[0]<<' '<<w[1]<<' '<<w[2]<<' '<<w[3]<<' '<<v<<'\n';}cout<<"END\n";}
int main(){vector<I> roots;for(int i=0;i<48;i++){W w;for(int&v:w)cin>>v;roots.push_back(pack(w));}for(int i=0;i<4;i++)roots.push_back(0);vector<Ch> e(9);e[0][0]=1;int j=0;for(I r:roots){j++;for(int n=min(j,8);n>0;--n)for(auto[x,v]:e[n-1])e[n][x+r]+=v;}Ch S=mul(mul(e[3],e[3]),e[3]);accum(S,mul(mul(e[2],e[3]),e[4]),-2);accum(S,mul(e[1],mul(e[4],e[4])),1);accum(S,mul(mul(e[2],e[2]),e[5]),1);accum(S,mul(mul(e[1],e[3]),e[5]),-1);for(auto[x,v]:S)assert(v>=0);out("S",S);out("E8",e[8]);}
