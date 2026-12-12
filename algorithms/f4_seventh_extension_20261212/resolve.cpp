#include "core.h"
#include "big.h"
#include "exactscalar.h"
int liftmod(const ZZ&v){return mpz_fdiv_ui(v.get_mpz_t(),P);}
int liftmod(const QQ&v){return red(int64_t(liftmod(v.get_num()))*inv(liftmod(v.get_den())));}
VR integral(const VQ&v){
 ZZ d=1;for(auto&x:v)if(x!=0)d=lcm2(d,x.get_den());
 VR r(v.size());for(int i=0;i<v.size();i++)if(v[i]!=0)r[i]=v[i].get_num()*(d/v[i].get_den());return r;
}
VQ ratvec(const VR&v){
 VQ r;for(auto&x:v)r.push_back(QQ(x));return r;
}
struct Basis{
 int n;
 MQ data; Elim mod;
 Basis(int n):n(n),mod(n){}
 bool pick(const VQ&r){
   sparse row;for(int i=0;i<n;i++)if(r[i]!=0){int x=liftmod(r[i]);if(x)row.emplace_back(i,x);}
   int k=mod.r;mod.step(row);
   if(k!=mod.r){data.push_back(r);return true;}
   return false;
 }
 MQ exact(){
   QS s(n);for(auto&v:data)s.push(v);
   auto z=s.kernel();integerbasis(z);assert(s.free()+data.size()==n);return z;
 }
};
using Kint=vector<VR>;
Kint zkernel(MQ&k){
 Kint z;
 for(auto&r:k){VR t;for(auto&v:r){assert(v.get_den()==1);t.push_back(v.get_num());}z.push_back(t);}
 return z;
}
void orth(const VQ&row,const Kint&k){
 if(k.empty()||k[0].empty())return;
 VR t=integral(row);VR v(k[0].size());
 for(int i=0;i<t.size();i++)if(t[i]!=0){
   for(int j=0;j<v.size();j++)if(k[i][j]!=0)mpz_addmul(v[j].get_mpz_t(),t[i].get_mpz_t(),k[i][j].get_mpz_t());
 }
 for(auto&x:v)assert(x==0);
}
// A modular row selection is followed by rational annihilator tests.
MQ span(const QT&data,int n,bool test=true){
    Basis B(n);
    vector<M> keys;for(auto&it:data)keys.push_back(it.first);
    sort(keys.begin(),keys.end());
    for(auto m:keys)B.pick(data.at(m));
    if(test){auto K=B.exact();auto W=zkernel(K);for(auto&[m,v]:data)orth(v,W);}
    return B.data;
}
int countread(const string&path){
 ifstream f(path);int n=0;f>>n;assert(f);return n;
}
QT load(const string&path,int width){
 ifstream f(path);int n;f>>n;assert(f);QT r;
 for(int j=0;j<n;j++){
   M m;f>>m;VQ v(width);for(auto&x:v)f>>x;assert(f);r[m]=move(v);
 }
 return r;
}
void appendq(QT&x,QT&y,int n,int s){
 for(auto&[m,v]:x)v.resize(n+s);
 for(auto&[m,v]:y)plusq(x[m],v,1,n+s,n);
}
struct Col{int d,dx,dy,i,j,off;};
int main(int argc,char**argv){
   startq();P=1009;
   int total=0,scalar_rank=0;map<W,pair<int,int>>dd;map<W,vector<Type>>order;
   Basis H(239),L(239),R(239);
   QT basisX;
   for(auto t:types){
      int u=countread("seed1048571/"+str(t.wt));if(!u)continue;
      dd[t.wt]={total,u};
      assert(u==countread("exact/"+str(t.wt)));
      auto l=load("qx/"+str(t.wt),t.copies);
      QS direct(t.copies);
      for(auto&[m,v]:l)if((m>>60)<4)direct.push(v);
      scalar_rank+=u*(t.copies-direct.free());
      for(auto&[m,v]:l)if((m>>60)<4)for(int k=0;k<u;k++){
         VQ row(239);for(int j=0;j<t.copies;j++)row[total+j*u+k]=v[j];
         H.pick(row);
      }
      total+=u*t.copies;
      for(auto mu:next_weights(t.wt))order[mu].push_back(t);
   }
   assert(total==239&&H.mod.r==152&&scalar_rank==152);
   vector<VQ> test;
   for(auto&[mu,cases]:order){
      QT x,y;int n=0,s=0;
      vector<Col> terms;
      for(auto t:cases){
         auto[off,dy]=dd.at(t.wt);int dx=t.copies;
         Cq c(t.wt,mu);int d=c.nc;if(!d)continue;
         string tag=str(t.wt)+"_"+str(mu);
         auto a=load("qx/"+tag,d*dx),b=load("qy/"+tag,d*dy);
         if(a.empty()||b.empty())continue;
         terms.push_back({d,dx,dy,n,s,off});
         appendq(x,a,n,d*dx);appendq(y,b,s,d*dy);
         n+=d*dx;s+=d*dy;
      }
      if(!n)continue;
      auto X=span(x,n),Y=span(y,s);
      QT weak;
      for(auto&[m,v]:x)if((m>>60)<4)weak.emplace(m,v);
      auto Z=span(weak,n,false);
      auto combine=[&](MQ&U,Basis&b,bool check){
         for(auto&A:U)for(auto&B:Y){
            VQ row(239);
            for(auto c:terms){
               for(int k=0;k<c.d;k++)for(int i=0;i<c.dx;i++)if(A[c.i+k*c.dx+i]!=0)
               for(int j=0;j<c.dy;j++)if(B[c.j+k*c.dy+j]!=0)row[c.off+i*c.dy+j]+=A[c.i+k*c.dx+i]*B[c.j+k*c.dy+j];
            }
            b.pick(row);if(check)test.push_back(move(row));
         }
      };
      combine(X,R,true);combine(Z,L,false);
      cout<<str(mu)<<" "<<x.size()<<" "<<y.size()<<" "<<n<<" "<<s<<" "<<X.size()<<" "<<Y.size()<<" "<<Z.size()<<" "<<R.mod.r<<" "<<L.mod.r<<endl;
      cerr<<"solved "<<str(mu)<<" "<<clock()/1e6<<endl;
   }
   assert(R.mod.r==234&&L.mod.r==149);
   // Test every compressed equation against all five integral null vectors.
   auto K=R.exact();auto Z=zkernel(K);
   for(auto&r:test)orth(r,Z);
   Basis F(5);
   for(auto&v:H.data){
      VQ q(5);for(int i=0;i<239;i++)if(v[i]!=0)plusq(q,K[i],v[i]);
      F.pick(q);
   }
   assert(F.mod.r==3);
   cout<<"dimension "<<total<<" scalar_rank "<<scalar_rank<<endl;
   cout<<"full_constraints "<<test.size()<<" exact_rank "<<R.mod.r<<" rank_k_on_kernel_at_least "<<F.mod.r<<" restricted_rank_at_least "<<L.mod.r<<endl;
   ofstream cert("kernel.txt");for(auto&v:K){for(int j=0;j<v.size();j++)cert<<(j?" ":"")<<v[j];cert<<"\n";}
}

