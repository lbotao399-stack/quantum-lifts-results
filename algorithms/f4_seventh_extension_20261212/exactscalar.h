using MQ=vector<VQ>;
struct QS{
 int n;map<int,VQ>basis;
 QS(int n):n(n){}
 void push(const VQ&r){
   assert(r.size()==n);VQ tmp=r;
   for(auto&[i,v]:basis)if(tmp[i]!=0){
      QQ a=tmp[i];for(int k=i;k<n;k++)if(v[k]!=0)tmp[k]-=a*v[k];
   }
   int j=0;while(j<n&&tmp[j]==0)j++;
   if(j==n)return;
   QQ z=tmp[j];for(int i=j;i<n;i++)if(tmp[i]!=0)tmp[i]/=z;
   basis[j]=move(tmp);
 }
 int free()const{return n-basis.size();}
 MQ kernel()const{
   MQ K(n,VQ(free()));int j=0;
   for(int i=0;i<n;i++)if(!basis.count(i))K[i][j++]=1;
   for(auto t=basis.rbegin();t!=basis.rend();++t){
      auto&[i,v]=*t;
      for(int k=i+1;k<n;k++)if(v[k]!=0)for(int h=0;h<j;h++)if(K[k][h]!=0)K[i][h]-=v[k]*K[k][h];
   }
   return K;
 }
};
void plusq(VQ&z,const VQ&v,const QQ&x,int n=0,int off=0){
 if(!z.size())z.resize(n?n:v.size());
 assert(z.size()>=v.size()+off);
 if(x==0)return;
 for(int i=0;i<v.size();i++)if(v[i]!=0)z[i+off]+=v[i]*x;
}
void exciteq(QT&z,const QT&v,const QQ&x,int e){
 for(auto&[m,u]:v)raising(m,e,[&](M b,int v){plusq(z[b],u,v*x);});
}
void integerbasis(MQ&K){
 if(!K.size())return;
 for(int j=0;j<K[0].size();j++){
   ZZ d=1;for(auto&v:K)d=lcm2(d,v[j].get_den());
   for(auto&v:K)v[j]*=d;
 }
}
MQ kq(vector<M>&mon,W a,bool lowmode=false){
 int n=mon.size();if(!n)return {};
 map<M,sparse>rr;
 for(int j=0;j<n;j++)for(int k=0;k<4;k++){
   S out;power(mon[j],lowmode?F[k]:E[k],1+a[k],1,out);
   for(auto[t,v]:out)if(v)rr[(M(k)<<52)|t].push_back({j,v});
 }
 QS q(n);
 for(auto&[_,v]:rr){VQ r(n);for(auto[j,x]:v)r[j]+=x;q.push(r);}
 auto K=q.kernel();integerbasis(K);return K;
}
struct IQ{
 W wt;map<M,int>lo,hi;ZZ norm;
 IQ(W x):wt(x){
   auto&mon=weights.at(W{}-wt);auto K=kq(mon,{},true);
   assert(K.size()&&K[0].size()==1);int j=0;
   for(auto m:mon){
      QQ y=K[j++][0];assert(y.get_den()==1 && y.get_num().fits_sint_p());
      int x=y.get_num().get_si();
      if(x){
        lo[m]=x;M mirror=0;int v=x;
        FOR_MASK(m,b){v*=conjsign[b]*sg(mirror,rev[b]);mirror|=bit(rev[b]);}
        hi[mirror]=v;
      }
   }
   norm=0;for(auto[a,v]:lo)for(auto[b,x]:hi)norm+=ZZ(v)*x*metric(a,b);assert(norm!=0);
 }
 QQ project(const IQ&part,int a){
    ZZ n=0;for(auto[u,z]:part.lo)if(!(u&bit(a)))for(auto[v,x]:hi)n+=ZZ(z)*x*sg(u,a)*metric(u|bit(a),v);
    return QQ(n)/norm;
 }
};
vector<IQ>q2,q3;
void startq(){
 init();extra();
 wed(2,0,{},0);q2.emplace_back(W{1,0,0,0});q2.emplace_back(W{0,1,0,0});weights.clear();
 wed(3,0,{},0);for(W w:vector<W>{{0,0,0,0},{0,0,0,2},{0,1,0,0},{2,0,0,0},{0,0,2,0}})q3.emplace_back(w);
}
using QPack=vector<QT>;
// Scalar PRV seeds in the five cube branches, with one-box transfer.
QPack sq(Type t){
 MQ qs[5];int dim=0;int ds[5];
 for(int i=0;i<5;i++){
    auto&r=q3[i];auto z=kq(weights[t.wt-r.wt],r.wt);
    ds[i]=z.size()?z[0].size():0;dim+=ds[i];qs[i]=move(z);
 }
 int off=0;QPack result(5);QT R;
 for(int i=0;i<5;i++){
    if(!ds[i])continue;
    auto&ir=q3[i];auto&mon=weights[t.wt-ir.wt];
    for(int j=0;j<mon.size();j++)plusq(result[i][mon[j]],qs[i][j],1,dim,off);
    off+=ds[i];clean(result[i]);
    for(int h=0;h<2;h++){
      auto&part=q2[h];QPack T(52);int done[52]={};
      function<void(int)> build=[&](int a){
        if(done[a])return;done[a]=1;
        auto wt=part.wt-w[a];int d=c2(ir.wt)-c2(wt);
        if(d<0)return;
        if(d==0){
          if(wt!=ir.wt)return;
          QQ s=ir.project(part,a);if(s==0)return;
          for(auto&[m,x]:result[i])plusq(T[a][m],x,s);clean(T[a]);return;
        }
        for(int k=0;k<24;k++){
          int e=pos[k],f=neg[k];
          for(auto[b,v]:Lie[f][a]){
            build(b);exciteq(T[a],T[b],QQ(v*D[e][f])/d,e);
          }
        }
        clean(T[a]);
      };
      for(int a=0;a<52;a++){
        build(a);
        for(auto&[m,x]:T[a])for(auto[b,v]:du[a])if(!(m&bit(b)))plusq(R[(M(h)<<52)|(m|bit(b))],x,sg(m,b)*v,dim);
      }
    }
 }
 clean(R);QS T(dim);for(auto&[_,v]:R)T.push(v);auto K=T.kernel();integerbasis(K);
 assert(T.free()==t.copies);
 for(auto&U:result){
   for(auto&[m,x]:U){VQ z(t.copies);for(int k=0;k<dim;k++)if(x[k]!=0)plusq(z,K[k],x[k]);x=move(z);}
   clean(U);
 }
 return result;
}
// Coupling the adjoint with the input representation.
struct Cq{
 W wt,mu;int nc=0;
 VQ s[52];bool at[52]={},done[52]={};
 struct Step{int j,f;QQ d;};vector<Step>st[52];
 Cq(W a,W b):wt(a),mu(b){
    vector<M> e;
    for(int i=0;i<52;i++)if(w[i]==mu-wt)e.push_back(bit(i));
    if(e.empty())return;
    auto z=kq(e,wt);nc=z[0].size();
    if(nc)for(int k=0;k<e.size();k++)s[__builtin_ctzll(e[k])]=z[k];
    for(int i=0;i<52;i++)build(i);
 }
 void build(int i){
   if(done[i])return;done[i]=true;
   if(s[i].size()){at[i]=true;return;}
   int d=c2(wt)-c2(mu-w[i]);if(d<=0)return;
   for(int r=0;r<24;r++){
     int e=pos[r],f=neg[r];
     for(int j=0;j<52;j++)for(auto[k,x]:Lie[e][j])if(k==i){
       build(j);
       if(at[j]){at[i]=true;st[i].push_back({j,f,QQ(-x*D[e][f])/d});}
     }
   }
 }
};
// The bracket on one marked slot of the second exterior triple.
QT xs(Cq&c,QPack&x,int dim){
 int n=dim*c.nc;QT out;
 for(int h=0;h<x.size();h++){
    if(x[h].empty())continue;
    QPack v(52);int got[52]={};
    function<void(int)>build=[&](int i){
      if(got[i])return;got[i]=1;
      if(c.s[i].size()){
        for(auto&[m,row]:x[h])for(int k=0;k<c.nc;k++)if(c.s[i][k]!=0)plusq(v[i][m],row,c.s[i][k],n,k*dim);
      }
      else for(auto&st:c.st[i]){
        build(st.j);exciteq(v[i],v[st.j],st.d,st.f);
      }
      clean(v[i]);
    };
    for(int i=0;i<52;i++)if(c.at[i]){
       build(i);
       for(auto&[m,vv]:v[i])FOR_MASK(m,a)for(auto[b,z]:Lie[i][a])
          plusq(out[(M(h)<<60)|(M(b)<<52)|(m^bit(a))],vv,z*sg(m,a),n);
    }
 }
 clean(out);return out;
}
void saveq(const string&name,const QT&v){
 ofstream f(name);assert(f);
 f<<v.size()<<'\n';vector<M>keys;
 for(auto&[m,r]:v)keys.push_back(m);
 sort(keys.begin(),keys.end());
 for(auto m:keys){f<<m;for(auto&q:v.at(m))f<<" "<<q;f<<'\n';}
}
void computex(){
 for(auto t:types){
    ifstream dims("seed1048571/"+str(t.wt));int n=0;dims>>n;assert(dims);
    auto x=sq(t);
    if(!n)continue;
    QT base;
    for(int i=0;i<5;i++)for(auto&[m,v]:x[i])base[m|(M(i)<<60)]=v;
    saveq("qx/"+str(t.wt),base);
    for(auto mu:next_weights(t.wt)){
       Cq c(t.wt,mu);if(!c.nc)continue;
       auto r=xs(c,x,t.copies);
       saveq("qx/"+str(t.wt)+"_"+str(mu),r);
    }
    cerr<<"X "<<str(t.wt)<<" "<<clock()/1e6<<endl;
 }
}

