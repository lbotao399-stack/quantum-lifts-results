#include <memory>
#include <cstdint>
#include <malloc.h>
// Reconnect two matrix slots of the invariant source, retaining the
// exterior order of both marked fields and every spectator.
#include <array>
#include <algorithm>
#include <vector>
#include <map>
#include <set>
#include <unordered_map>
#include <string>
#include <cassert>
#include <numeric>
#include <cstdio>
using namespace std;
using I=long long;using W=string;using M=vector<W>;
namespace action {
inline I checked(__int128 a){if(a>__INT64_MAX__||a<-__INT64_MAX__)abort();return (I)a;}
inline int sgn(int k){return 1-2*(k&1);}
struct Q{
    I n=0,d=1;
    void add(I x,I y=1){
        if(!x)return;
        I a=gcd(d,y);n=checked((__int128)n*(y/a)+(__int128)x*(d/a));d=checked((__int128)d*(y/a));
        a=gcd(n,d);d/=a;n/=a;
    }
};
// Colours 0,1,2 are scalars, 3 and 4 are plus and minus, 5+i
// denotes the divided second jet missing flavour i.
inline int odds(W const&t){int r=0;for(int x:t)r+=x>2;return r;}
W rot(W const&t,int i){return t.substr(i)+t.substr(0,i);}
W rev(W const&t){return W(t.rbegin(),t.rend());}
int canonical(W&t){
    int d=odds(t),n=t.size();if(n<2)return 0;
    W best=t;int sign=1;
    for(int r=0;r<2;r++){
        W b=r?rev(t):t;
        int s=r?sgn(n+d*(d-1)/2):1;
        for(int i=0;i<n;i++){
            if(b[i]<=best[0]){
                W x=rot(b,i);
                if(x<best){best=x;sign=s;}
                else if(x==best&&s!=sign)return 0;
            }
            if(b[i]>2)s*=sgn(d-1);
        }
    }
    t=best;return sign;
}
int canon(M&m){
    int s=1;bool parity[16];
    for(int i=0;i<(int)m.size();i++){
        if(!(s*=canonical(m[i])))return 0;
        if((parity[i]=odds(m[i])%2)){
            for(int j=0;j<i;j++)if(parity[j]){
                if(m[j]==m[i])return 0;
                if(m[j]>m[i])s=-s;
            }
        }
    }
    sort(m.begin(),m.end());return s;
}
int orbit(W const&t){
    int n=t.size(),period=0;W r=rev(t);bool refl=false;
    for(int i=0;i<n;i++){
        period+=t==rot(t,i);refl|=r==rot(t,i);
    }
    return (refl?1:2)*n/period;
}
W pack(const M&m){W w;for(auto&t:m){w+=char(t.size());w+=t;}return w;}
M unpack(const W&w){M m;for(int i=0;i<(int)w.size();){int n=w[i++];m.push_back(w.substr(i,n));i+=n;}return m;}
// Four bits per letter, with an end flag at the last letter in each trace.
// Every key ends in a nonzero nibble, so the length is implicit.
uint64_t compact(const M&m){
    uint64_t u=0; unsigned b=0;
    for(auto&t:m){
        assert(!t.empty());
        for(unsigned j=0;j<t.size();j++){
            unsigned x=(unsigned char)t[j]; assert(x<8 && b<60);
            u|=uint64_t(x+(j+1==t.size()?8:0))<<b;b+=4;
        }
    }
    assert(u);return u;
}
M restore(uint64_t u){
    M m; W t;
    while(u){
        t+=char(u&7);
        if(u&8){m.push_back(t);t.clear();}
        u>>=4;
    }
    assert(t.empty());return m;
}
struct Layout{
    W l;int b[32],a[32],idx[32],n;
    Layout(const M&m){
        int k=0;for(int i=0;i<int(m.size());i++){
            int z=m[i].size();
            for(int j=0;j<z;j++){idx[k+j]=i;a[k+j]=k+(j+1)%z;b[k+j]=k+(j+z-1)%z;}
            l+=m[i];k+=z;
        }
        n=k;assert(n<=14);
    }
    // Replace two directed bonds by the cut reconnections. Track orientation
    // of every letter by its entry slot. Loops on the same bond are separate.
    template<class F>void cuts(int x,int y,int twist,F emit){
        int adj[32];for(int i=0;i<n;i++){
            adj[2*i+1]=2*a[i];adj[2*a[i]]=2*i+1;
        }
        int u=2*x+1,v=2*y+1,r=adj[u],s=adj[v];
        if(twist==1){adj[u]=s;adj[s]=u;adj[v]=r;adj[r]=v;}
        if(twist==2){adj[u]=v;adj[v]=u;adj[r]=s;adj[s]=r;}
        int seen=0,sign=1;
        M layout;layout.reserve(7);
        for(int i=0;i<n;i++)if(!(seen>>i&1)){
            int k=i*2;W t;
            do{
                sign*=sgn(k);seen|=1<<(k/2);t+=char(k/2);k=adj[k^1];
            }while(k!=2*i);
            if(t.size()<2)return;
            layout.push_back(t);
        }
        emit(layout,sign);
    }
    void inverse(set<uint64_t>&out){
        for(int i=0;i<n;i++)if(l[i]==3)for(int j=0;j<n;j++)if(l[j]==4){
            auto visit=[&](const M&layout,int){
                for(int k=0;k<2;k++){
                    int u=k?i:j,v=k?j:i;
                    bool ok=true;
                    for(auto&t:layout)if((t.size()&1)&&t.find(char(u))!=W::npos)ok=false;
                    if(!ok)continue;
                    for(int f=0;f<3;f++){
                        M m=layout;
                        for(W&t:m)for(char&c:t)c=(c==u?5+f:(c==v?f:l[int(c)]));
                        if(canon(m))out.insert(compact(m));
                    }
                }
            };
            cuts(i,j,0,visit);
            for(int x:{i,b[i]})for(int y:{j,b[j]}){
                if(x!=y){cuts(x,y,1,visit);cuts(x,y,2,visit);}
                else for(int z=0;z<n;z++)if(z!=x){cuts(x,z,1,visit);cuts(x,z,2,visit);}
            }
        }
    }
    template<class F>void forward(F emit){
        int psi=0;while(psi<n&&l[psi]<5)psi++;
        assert(psi<n);int f=l[psi]-5;
        // Move psi to the front. The complementary scalar is even.
        int front=sgn(odds(l.substr(0,psi))+f+1);
        for(int j=0;j<n;j++)if(l[j]==f){
            for(int x:{b[psi],psi})for(int y:{b[j],j}){
                int comm=sgn((x==psi)+(y==j));
                auto visit=[&](M const&layout,int orient){
                    for(int swap=0;swap<2;swap++){
                        int sign=front*comm*orient*sgn(swap);
                        M m=layout;
                        unsigned mask=0;
                        for(W&t:m)for(char&c:t){
                            int k=c,ord=k==psi?0:(k==j?1:k+2);
                            int v=(k==psi?3+swap:k==j?4-swap:l[k]);
                            if(v>=3){
                                sign*=sgn(__builtin_popcount(mask>>ord));
                                mask|=1u<<ord;
                            }
                            c=v;
                        }
                        if((sign*=canon(m)))emit(pack(m),sign);
                    }
                };
                if(x==y){
                    cuts(x,y,0,[&](const M&t,int s){visit(t,10*s);});
                }else{
                    cuts(x,y,1,visit);
                    cuts(x,y,2,[&](const M&t,int s){visit(t,-s);});
                }
            }
        }
    }
};
int representative(M const&m,W&best){
    W perm{0,1,2};int sign=0;
    do{
        for(int s=0;s<=1;s++){
            M a=m;
            for(auto&t:a)for(char&c:t){
                if(c<3)c=perm[int(c)];
                else if(c<5)c=s?7-c:c;
                else {int f=c-5; c=5+perm[f];}
            }
            // determinant of the scalar permutation on the source cancels
            // that of the exterior pair, leaving its omitted-index sign.
            int orient=sgn(s);
            for(auto&t:m)for(int c:t)if(c>=5)orient*=sgn(c-5+perm[c-5]);
            orient*=canon(a);assert(orient);
            W key=pack(a);
            if(best.empty()||key<best){best=key;sign=orient;}
            else if(key==best&&orient!=sign)return 0;
        }
    }while(next_permutation(perm.begin(),perm.end()));
    return sign;
}
// With three identical scalar powers of each species and three jets of
// each handedness, exactly five of the fifteen 2x2 steps are diagonal.
// The other ten alternate on every closed component.
struct Spin {
    int table[1<<12]={};
    struct Assignment { uint16_t H,E;int8_t sign; };
    map<W,vector<Assignment>> assignments;
    Spin(){
        // Generate det(partial_X)^3 with all Taylor factorials.
        W p{0,1,2};
        vector<int> terms;
        do{
            int a=0;for(int i=0;i<3;i++)a+=1<<(6*i+2*p[i]);
            terms.push_back(a*sgn((p[0]>p[1])+(p[1]>p[2])+(p[0]>p[2])));
        }while(next_permutation(p.begin(),p.end()));
        for(int a:terms)for(int b:terms)for(int c:terms){
            int x=abs(a)+abs(b)+abs(c),fac=1;
            for(int i=0;i<9;i++){int k=(x>>(2*i))&3;fac*=k==3?6:k==2?2:1;}
            table[x&4095]+=sgn((a<0)+(b<0)+(c<0))*fac;
        }
    }
    const vector<Assignment>& spinors(const M&m){
        W shape;for(auto&t:m)shape+=char(t.size());
        auto [it,fresh]=assignments.try_emplace(shape);
        auto&out=it->second;if(!fresh)return out;
        // A binary spin at each bead fixes the incoming and outgoing
        // auxiliary leg. H=diagonal, E=0->1, F=1->0.
        for(unsigned mask=0;mask<(1<<15);mask++){
            int shift=0;unsigned next=0;
            for(int k:shape){
                unsigned part=(mask>>shift)&((1<<k)-1);
                next|=((part>>1)|((part&1)<<(k-1)))<<shift;shift+=k;
            }
            unsigned h=(~(mask^next))&32767;
            if(__builtin_popcount(h)==5)
                out.push_back({uint16_t(h),uint16_t((~mask)&next),int8_t(sgn(__builtin_popcount(h&mask)))});
        }
        return out;
    }
    static int one(unsigned h,unsigned e,unsigned g){
        return __builtin_popcount(h&g)+4*__builtin_popcount(e&g)+16*__builtin_popcount((~(h|e))&g);
    }
    static int eps(unsigned h,unsigned e,unsigned g){
        unsigned a=h&g,b=e&g,c=g^a^b;
        return sgn((a>b)+(a>c)+(b>c));
    }
    // A collision recomputes the full coefficient and replaces the old entry.
    uint64_t keys[8192]={};I values[8192]={};
    I direct(M m){
        int phase=canon(m);if(!phase)return 0;
        uint64_t key=compact(m);
        unsigned index=(key*0x9e3779b97f4a7c15ULL)>>51;
        if(keys[index]==key)return phase*values[index];
        unsigned g[5]={};int count=0,pm=0,odd=0;
        for(auto&t:m)for(int x:t){
            if(x==3)pm+=odd;
            odd+=x==4;
            g[x]|=1u<<count++;
        }
        assert(count==15);I sum=0;
        for(auto a:spinors(m)){
            if(__builtin_popcount(a.H&g[3])!=1||__builtin_popcount(a.E&g[3])!=1||
               __builtin_popcount(a.H&g[4])!=1||__builtin_popcount(a.E&g[4])!=1)continue;
            int k=one(a.H,a.E,g[0])+64*one(a.H,a.E,g[1])+4096*one(a.H,a.E,g[2]);
            // Last row fixed by equal column margins. Verify this for every surviving spin.
            for(int i=0;i<3;i++){
                int b=2*i;
                assert(((k>>b)&3)+((k>>(6+b))&3)+((k>>(12+b))&3)==3);
            }
            sum+=a.sign*table[k&4095]*eps(a.H,a.E,g[3])*eps(a.H,a.E,g[4]);
        }
        // Six markers introduce (-1)^15 when moved past the odd jets.
        keys[index]=key;values[index]=sgn(pm+15)*sum;
        return phase*sgn(pm+15)*sum;
    }
    Q leading(M m){
        auto where=find_if(m.begin(),m.end(),[](auto&t){return any_of(t.begin(),t.end(),[](int x){return x>=5;});});
        W active=*where;int n=active.size()+1;
        assert(n%2);
        m.erase(where);
        int num=1,den=4*n,nodd=1,rep=0;W last;
        for(auto&t:m){
            rep=t==last?rep+1:1;last=t;
            num*=sgn(t.size()+1)*orbit(t);nodd+=t.size()%2;
            den*=2*t.size()*rep;
        }
        I sum=0;set<W> done;
        for(int r=0;r<2;r++){
            W a=r?rev(active):active;
            for(int i=0;i<n-1;i++){
                W tr=rot(a,i);if(!done.insert(tr).second)continue;
                int j=0;while(tr[j]<5)j++;
                int f=tr[j]-5, x=f==0?1:0,y=f==2?1:2;
                W mid=tr.substr(0,j),tail=tr.substr(j+1);
                M test=m;test.push_back(tr);M copy=test;
                int align=canon(copy);assert(align);
                for(int l=0;l<=(int)tail.size();l++){
                    W pre=rev(tail.substr(l)),end=tail.substr(0,l);
                    int u=odds(pre),v=odds(mid);
                    int spin=sgn(u*(v+odds(end))+u*(u-1)/2+v);
                    for(int revpair=0;revpair<2;revpair++){
                        if(revpair)swap(x,y);
                        test.back()=pre+char(x)+mid+char(y)+end;
                        sum+=spin*align*sgn(revpair+odds(active)-1)*direct(test);
                        if(revpair)swap(x,y);
                    }
                }
            }
        }
        Q q;q.add(sum*num,den*nodd);return q;
    }
};
using Weight=array<I,16>;
}
extern "C" void contraction(int n,const unsigned char* records,const I* coeff,I* output,const char* path){
    using namespace action;
    set<uint64_t> parents;map<W,Weight> test;
    for(int j=0;j<n;j++,records+=32){
        W w((const char*)records+1,records[0]);M m=unpack(w);
        int c=canon(m);assert(c);W key=pack(m);
        if(!test.count(key))Layout(m).inverse(parents);
        test[key][coeff[2*j]]+=coeff[2*j+1]*c;
    }
    map<W,Weight> reduced;
    for(auto k:parents){
        M m=restore(k);assert(compact(m)==k);Weight wt={};
        Layout(m).forward([&](const W&result,int s){
            auto it=test.find(result);if(it!=test.end())
                for(int i=0;i<16;i++)wt[i]+=s*it->second[i];
        });
        if(wt==Weight{})continue;
        W rep;int s=representative(m,rep);if(!s)continue;
        auto &v=reduced[rep];for(int i=0;i<16;i++)v[i]+=wt[i]*s;
    }
    size_t parent_count=parents.size();
    parents.clear();test.clear();malloc_trim(0);
    FILE* file=fopen(path,"w");assert(file);
    unique_ptr<Spin> spin(new Spin());
    Q sum[16];int used=0,nonzero=0;
    for(auto&kv:reduced)if(kv.second!=Weight{}){
        Q q=spin->leading(unpack(kv.first));
        for(int c:kv.first)fprintf(file,"%02x",c);
        fprintf(file," %lld/%lld",q.n,q.d);
        for(int j=0;j<16;j++)if(kv.second[j]){
            sum[j].add(checked((__int128)q.n*kv.second[j]),q.d);
            fprintf(file," %d:%lld",j,kv.second[j]);
        }
        used++;nonzero+=q.n!=0;
        fprintf(file,"\n");
    }
    fclose(file);
    for(int j=0;j<16;j++){output[2*j]=sum[j].n;output[2*j+1]=sum[j].d;}
    output[32]=parent_count;output[33]=reduced.size();output[34]=used;output[35]=nonzero;
}
// Return all nonzero terms of the literal lower one-loop action in the
// orthogonal canonical basis. No quotient or terminal reduction here.
extern "C" int qone(const unsigned char* input,unsigned char* buffer,I* coeff){
    using namespace action;
    W w((const char*)input+1,input[0]);M m=unpack(w);
    int total=0;
    Layout(m).forward([&](const W&k,int s){
        assert(k.size()<32&&total<256);
        unsigned char* ptr=buffer+32*total;
        ptr[0]=k.size();copy(k.begin(),k.end(),ptr+1);coeff[total++]=s;
    });
    return total;
}
