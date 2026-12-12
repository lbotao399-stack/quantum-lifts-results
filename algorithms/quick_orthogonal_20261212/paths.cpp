// Simultaneous ordered trace and native raw Pfaffian evaluation, at most
// two marked extended paths. All rational divisions occur outside the DP.
#include <algorithm>
#include <map>
#include <vector>
#include <unordered_map>
#include <string>
#include <cassert>
#include <cstdlib>
using namespace std;
using I=long long; using U=unsigned long long;
using P=unordered_map<U,I>;
using W=string;
static inline int sgn(int x){return 1-2*(x&1);}
static inline int ext(int a,int b){int d=0;for(;b;b&=b-1)d+=__builtin_popcount(a>>(__builtin_ctz(b)+1));return sgn(d);}
static inline void inc(I &x,__int128 y){ y+=x; if(y>__INT64_MAX__||y<-__INT64_MAX__)abort(); x=(I)y; }
static inline void trim(P&a){for(auto it=a.begin();it!=a.end();)if(!it->second)it=a.erase(it);else++it;}
struct Edge{int l,r,s;U key;};
static const int mat[4][4]={{1,0,0,-1},{0,1,0,0},{0,0,1,0},{1,0,0,1}};
struct Rel{
    map<W,vector<Edge>> catalog;
    map<W,P> raw,sites,ordered;
    map<pair<W,int>,P> powers;
    unordered_map<U,I> align;
    int maxpath=1;
    // key bits 0..7 exterior,8..9 marked tiles, 10..36 scalar powers.
    inline bool compatible(U a,U b){
        if(a&b&1023)return false;
        U w=(a>>10)+(b>>10);
        // Every exponent in the quadratic determinant differential is <=2.
        return !(w&(0444444444ULL)) && !(w&(w>>1)&0111111111ULL);
    }
    void muladd(P& out,const P&a,const P&b,int scale=1){
        if(a.empty()||b.empty())return;
        for(auto [x,u]:a)for(auto [y,v]:b)if(compatible(x,y))
            inc(out[x+y],(__int128)u*v*scale*ext(x&255,y&255));
    }
    const P& cyclic(const W&w){
        auto [it,fresh]=raw.try_emplace(w);
        P& out=it->second;if(!fresh)return out;
        int n=w.size();
        for(int cut=0;cut<min(n,maxpath);cut++){
            W v=w.substr(n-cut)+w.substr(0,n-cut);
            int a=0,b=0;
            for(int j=0;j<n;j++)(j<cut?a:b)+=(v[j]>=3);
            P dp[17][2][2];
            for(int i=0;i<n;i++){
                for(int k=i?1:cut+1;k<=maxpath&&k+i<=n;k++){
                    auto it=catalog.find(v.substr(i,k));if(it==catalog.end())continue;
                    for(auto e:it->second){
                        if(i==0)dp[k][e.l][e.r][e.key]+=sgn(a*b)*e.s;
                        else for(int j=0;j<2;j++) for(auto [x,u]:dp[i][j][e.l])
                           if(u&&compatible(x,e.key))inc(dp[i+k][j][e.r][x+e.key],-(__int128)e.s*u*ext(x&255,e.key&255));
                    }
                }
            }
            for(int j=0;j<2;j++)for(auto [x,u]:dp[n][j][j])inc(out[x],u);
        }
        trim(out);return out;
    }
    static int shuffle(const W&a,const W&b){return sgn(count(a.begin(),a.end(),4)*count(b.begin(),b.end(),3));}
    template<class F> void splits(const W&w,F func){
        W a,b; int n=w.size();
        for(int m=1;m<(1<<n)-1;m++){
            a.clear();b.clear();bool ok=true;
            for(int i=0;i<n;i++){
                if(i&&w[i]==w[i-1]&&((m>>(i-1))&3)==2){ok=false;break;}
                ((m>>i)&1?a:b).push_back(w[i]);
            }
            if(ok)func(a,b,shuffle(a,b));
        }
    }
    // For the ordered trace variable, strip the Cartan i^length factor.
    // det(I+A)=1+Tr A+det A. All entries have even combined parity.
    vector<Edge> terms(W w){
        vector<Edge> v;
        do{
            int s=sgn(find(w.begin(),w.end(),4)<find(w.begin(),w.end(),3)&&count(w.begin(),w.end(),3));
            auto it=catalog.find(w);
            if(it!=catalog.end())for(auto e:it->second){e.s*=s;v.push_back(e);}
        }while(next_permutation(w.begin(),w.end()));
        return v;
    }
    const P& site(const W&w){
        auto [it,fresh]=sites.try_emplace(w);
        P& out=it->second;if(!fresh||w.empty()||w.size()%2||w.size()>2*maxpath)return out;
        for(auto e:terms(w))if(e.l==e.r)out[e.key]+=e.s;
        splits(w,[&](const W&a,const W&b,int s){
            if(int(a.size())>maxpath||int(b.size())>maxpath)return;
            auto left=terms(a),right=terms(b);
            for(auto x:left)if(x.l==0)for(auto y:right)if(y.l==1&&x.r!=y.r&&compatible(x.key,y.key))
                out[x.key+y.key]+=s*x.s*y.s*sgn(x.r)*ext(x.key&255,y.key&255);
        });
        trim(out);return out;
    }
    const P& powpart(const W&w,int n){
        if(n==1)return site(w);
        auto [it,fresh]=powers.try_emplace({w,n});
        P& out=it->second;if(!fresh)return out;
        splits(w,[&](const W&a,const W&b,int s){
            if(a.size()%2||int(b.size())<2*(n-1)||int(a.size())>2*maxpath)return;
            const P&u=site(a);if(!u.empty())muladd(out,u,powpart(b,n-1),s);
        });
        trim(out);return out;
    }
    const P& comm(const W&w){
        auto [it,fresh]=ordered.try_emplace(w);
        P& out=it->second;if(!fresh)return out;
        for(int n=1;2*n<=int(w.size());n++){
            assert(12%n==0);
            for(auto [x,u]:powpart(w,n))inc(out[x],u*sgn(n+1)*(12/n));
        }
        trim(out);return out;
    }
    I contraction(const W&m,bool mode){
        vector<const P*> rows;
        int pos=0;
        while(pos<(int)m.size()){
            int n=m[pos++];W t=m.substr(pos,n);pos+=n;
            auto &v=mode?comm(t):cyclic(t);
            if(v.empty())return 0;
            rows.push_back(&v);
        }
        // Keep written order for factors carrying odd exterior degree.
        P v{{0,1}},u;
        for(auto row:rows){
            u.clear();muladd(u,v,*row);trim(u);v.swap(u);if(v.empty())return 0;
        }
        I out=0;
        for(auto [x,c]:align){auto q=v.find(x);if(q!=v.end())inc(out,(__int128)q->second*c);}
        return out;
    }
};
extern "C" void relations(int n,const int* cat,int nproj,const I* proj,int count,const unsigned char* buffer,int first,I* values){
    Rel r;
    for(int i=0;i<n;i++,cat+=9){
        W w;for(int j=0;j<cat[0];j++)w+=char(cat[j+1]);
        r.maxpath=max(r.maxpath,int(w.size()));
        U key=cat[5]+(U(cat[6])<<10)+(cat[7]<<8);
        for(int j=0;j<4;j++)if(mat[cat[4]][j])
           r.catalog[w].push_back({j/2,j%2,mat[cat[4]][j]*cat[8],key});
    }
    for(int i=0;i<nproj;i++)r.align[proj[2*i]]=proj[2*i+1];
    for(int i=0;i<count;i++,buffer+=32)
        values[i]=buffer[0]?r.contraction(W((const char*)buffer+1,buffer[0]),i<first):0;
}
