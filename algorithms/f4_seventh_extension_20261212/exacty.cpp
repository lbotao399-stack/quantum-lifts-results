#include "core.h"
#include "big.h"
#include "exactscalar.h"
int score(W t){return c2(t)-c2(W{}-t);}
MQ inverseq(MQ g){
 int n=g.size();MQ y(n,VQ(n));for(int i=0;i<n;i++)y[i][i]=1;
 for(int i=0;i<n;i++){
    assert(g[i][i]!=0);QQ a=g[i][i];
    for(auto&q:g[i])q/=a;for(auto&q:y[i])q/=a;
    for(int k=0;k<n;k++)if(k!=i&&g[k][i]!=0){
       QQ x=-g[k][i];plusq(g[k],g[i],x);plusq(y[k],y[i],x);
    }
 }
 return y;
}
void diff(Layer&v,Layer&w){
 if(w.num.empty())return;
 ZZ h=lcm2(v.d,w.d),u=h/v.d,a=h/w.d;
 if(u!=1)for(auto&[m,x]:v.num)for(auto&q:x)q*=u;
 for(auto&[m,x]:w.num){
   auto&b=v.num[m];
   if(!b.size())b.resize(x.size());
   for(int i=0;i<x.size();i++)b[i]-=a*x[i];
 }
 v.d=h;shrink(v);
}
// Split D_i y by descending height. Remove each isotypic contribution exactly.
void exactfast(Type t){
 W l=t.wt;Ghost y(l);
 vector<int> ids(52);iota(ids.begin(),ids.end(),0);
 stable_sort(ids.begin(),ids.end(),[](int a,int b){return score(w[a])>score(w[b]);});
 vector<W>order;for(int a:ids)if(dom(l+w[a])&&find(order.begin(),order.end(),l+w[a])==order.end())order.push_back(l+w[a]);
 for(auto mu:order){
    Cq c(l,mu);int n=c.nc;if(!n)continue;
    Layer h[52];vector<int>top;
    for(int i=0;i<52;i++)if(l+w[i]==mu){
       top.push_back(i);h[i]=move(y.y[i]);y.y[i]=Layer();
    }
    MQ g(n,VQ(n));
    for(int i:top)for(int j:top)if(B[i][rev[j]])
       for(int k=0;k<n;k++)plusq(g[k],c.s[j],B[i][rev[j]]*conjsign[j]*c.s[i][k]);
    auto ig=inverseq(g);
    QT out;
    for(int i:top){
       VQ s(n);for(int j=0;j<n;j++)plusq(s,ig[j],c.s[i][j]);
       for(auto&[m,x]:h[i].num){
           VQ v;for(auto&q:x)v.push_back(QQ(q)/h[i].d);
           for(int k=0;k<n;k++)if(s[k]!=0)plusq(out[m],v,s[k],n*y.dim,k*y.dim);
       }
    }
    clean(out);
    // At zero adjoint weight the top coordinates must lie in the whole
    // contravariant span of the seeds. Check this before removing them.
    if(top.size()>1)for(int i:top){
       VQ s(n);
       for(int j:top)if(B[i][rev[j]])plusq(s,c.s[j],B[i][rev[j]]*conjsign[j]);
       QT residual;
       for(auto&[m,x]:h[i].num)for(auto&v:x)residual[m].push_back(QQ(v)/h[i].d);
       for(auto&[m,x]:out){
          auto&v=residual[m];if(v.empty())v.resize(y.dim);
          for(int k=0;k<n;k++)if(s[k]!=0)
             for(int j=0;j<y.dim;j++)v[j]-=s[k]*x[k*y.dim+j];
       }
       clean(residual);assert(residual.empty());
    }
    saveq("qy/"+str(l)+"_"+str(mu),out);
    if(!out.size())continue;
    for(int i:ids){
       if(score(l+w[i])>=score(mu))continue;
       int d=c2(mu)-c2(l+w[i]);if(d<=0)continue;
       struct Term{int j,f,v;};vector<Term>steps;
       for(int k=0;k<24;k++){
         int e=pos[k],f=neg[k];
         for(auto[j,v]:Lie[e][i])if(!h[j].num.empty()){
           h[i].d=lcm2(h[i].d,h[j].d);
           steps.push_back({j,f,v*D[e][f]});
         }
       }
       if(!steps.size())continue;
       for(auto[j,f,v]:steps){
         ZZ a=h[i].d/h[j].d;
         if(a==1){
           for(auto&[m,x]:h[j].num)raising(m,f,[&](M b,int c){plusrow(h[i].num[b],x,c*v);});
         }else{
           for(auto&[m,x]:h[j].num){
              VR tmp=x;for(auto&q:tmp)q*=a;
              raising(m,f,[&](M b,int c){plusrow(h[i].num[b],tmp,c*v);});
           }
         }
       }
       h[i].d*=d;shrink(h[i]);diff(y.y[i],h[i]);
    }
 }
 for(int i=0;i<52;i++)assert(y.y[i].num.empty());
 cerr<<"Y "<<str(l)<<" "<<clock()/1e6<<endl;
 ofstream fin("qy/"+str(l)+".done");fin<<y.dim<<endl;
}
int main(int argc,char**argv){startq();for(int i=atoi(argv[1]);i<=atoi(argv[2]);i++){
    auto t=types[i];if(!ifstream("exact/"+str(t.wt))||ifstream("qy/"+str(t.wt)+".done"))continue;
    exactfast(t);
}}

