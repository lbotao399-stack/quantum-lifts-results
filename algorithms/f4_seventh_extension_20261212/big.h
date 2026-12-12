#include<gmpxx.h>
using ZZ=mpz_class;
using QQ=mpq_class;
template<class Z>void plusrow(vector<Z>&u,const vector<Z>&v,int a){
 if(!u.size())u.resize(v.size());assert(v.size()==u.size());
 for(int j=0;j<v.size();j++)u[j]+=v[j]*a;
}
using VR=vector<ZZ>;
using VQ=vector<QQ>;
using ZT=Dict<VR>;
using QT=Dict<VQ>;
struct Layer{ZT num;ZZ d=1;};
template<class Z>void clean(Dict<vector<Z>>&v){
  for(auto it=v.begin();it!=v.end();){
    if(!any_of(it->second.begin(),it->second.end(),[](const Z&x){return x!=0;}))it=v.erase(it);else ++it;
  }
}
void shrink(Layer&l){
 clean(l.num);if(l.d==1)return;ZZ g=l.d;
 for(auto&[m,x]:l.num){for(auto&v:x){mpz_gcd(g.get_mpz_t(),g.get_mpz_t(),v.get_mpz_t());if(g==1)return;}}
 for(auto&it:l.num)for(auto&q:it.second)q/=g;l.d/=g;
}
ZZ lcm2(const ZZ&a,const ZZ&b){ZZ d;mpz_lcm(d.get_mpz_t(),a.get_mpz_t(),b.get_mpz_t());return d;}
int bits(const ZZ&a){return mpz_sizeinbase(a.get_mpz_t(),2);}
void testseed(const ZT&in,W target,W exponent){
 ZT rr;
 for(auto&[m,x]:in){
   assert(pop(m)==5&&(m>>52)==0);W wt{};FOR_MASK(m,a)wt=wt+w[a];assert(wt==target);
   contraction(m,[&](M u,int z){plusrow(rr[u],x,z);});
   for(int j=0;j<4;j++){
      S r;power(m,E[j],exponent[j]+1,1,r);
      for(auto&[u,z]:r)if(z)plusrow(rr[u|(M(1+j)<<60)],x,z);
   }
 }
 clean(rr);if(!rr.empty()){cerr<<"irreducibility failure "<<rr.size()<<endl;abort();}
}
// Integral ghost seed verification and exact assembly of all f_a.
struct Ghost {
 int dim=0;Layer y[52];
 bool frozen[52]={};
 Ghost(W wt){
    ifstream in("exact/"+str(wt));assert(in);in>>dim;
    int a;M m;
    while(in>>a>>m){
      assert((a==9||a==17)&&!y[a].num.count(m));VR row(dim);for(auto&v:row)in>>v;assert(in);y[a].num[m]=move(row);
    }
    // A nonzero diagonal minor on the integral columns certifies independence.
    vector<bool> witness(dim);
    for(int k:{9,17})for(auto&[mask,row]:y[k].num){
      int p=-1;
      for(int i=0;i<dim;i++)if(row[i]!=0){
        if(p!=-1){p=-2;break;} p=i;
      }
      if(p>=0)witness[p]=true;
    }
    assert(dim>0&&all_of(witness.begin(),witness.end(),[](bool x){return x;}));
    for(int i=1;i<=2;i++){
       int k=__builtin_ctzll(low[i]^low[0]);
       testseed(y[k].num,wt+wl[i],W{}-wl[i]);
    }
    for(int i=0;i<52;i++)descend(i);
    ZZ scale=1;for(auto&l:y)scale=lcm2(scale,l.d);
    int nb=0;ZT r;
    for(int i=0;i<52;i++){
       ZZ d=scale/y[i].d;
       for(auto&[m,u]:y[i].num){
          VR x=u;for(auto&v:x){v*=d;nb=max(nb,bits(v));}
          for(auto[b,v]:du[i]){
              if(!(m&bit(b)))plusrow(r[(M(1)<<62)|(m|bit(b))],x,sg(m,b)*v);
              FOR_MASK(m,c)for(auto[e,z]:Lie[b][c])plusrow(r[(M(e)<<52)|(m^bit(c))],x,sg(m,c)*v*z);
          }
       }
    }
    auto count=r.size();clean(r);if(!r.empty()){cerr<<"mixed or spin failure "<<r.size()<<endl;abort();}
    cerr<<"G "<<str(wt)<<" "<<dim<<" "<<count<<" "<<nb<<" "<<scale<<" "<<clock()/1e6<<endl;
 }
 void descend(int a){
   if(frozen[a])return;frozen[a]=1;
   if(den[a]<=0)return;
   Layer&out=y[a];
   struct T{int b,e,x;};vector<T>steps;
   for(int i=0;i<24;i++)for(auto[b,v]:Lie[neg[i]][a]){
      descend(b);out.d=lcm2(out.d,y[b].d);steps.push_back({b,pos[i],v*D[pos[i]][neg[i]]});
   }
   for(auto [b,e,x]:steps){
      ZZ d=out.d/y[b].d;
      for(auto&[m,u]:y[b].num){
         if(d==1)raising(m,e,[&](M z,int v){plusrow(out.num[z],u,v*x);});
         else{VR w=u;for(auto&v:w)v*=d;raising(m,e,[&](M z,int v){plusrow(out.num[z],w,v*x);});}
      }
   }
   out.d*=den[a];shrink(out);
 }
};

