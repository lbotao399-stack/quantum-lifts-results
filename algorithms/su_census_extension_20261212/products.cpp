#include "map.hpp"
#include <sys/resource.h>
long rss(){rusage r;getrusage(RUSAGE_SELF,&r);return r.ru_maxrss;}
using PW=vector<Step>;
using Pieces=map<int,Mat>;
template<class Act> void addplans(const Shape&a,const vector<int>&orders,Act act){
 Plan p(0,0);
 auto rec=[&](auto&&rec,int k,int z)->void{
  int u=p.hist.size();auto s=p.coeff;
  if(k>int(a.size())&&z==int(orders.size())){act(p.hist.back().b,p);return;}
  if(k<=int(a.size())){
   auto&v=a[k-1];for(int r=0;r<int(v.size());r++)for(int c=0;c<v[r];c++)p.push({k,0,c,r});
  }
  auto fun=[&](auto&&f,int j)->void{
   if(j==int(orders.size())||orders[j]!=k){rec(rec,k+1,j);return;}
   S t=p.hist.back().b.size()<size_t(k)?"":p.hist.back().b.back();
   for(int r:adders(t)){
    auto q=p.coeff;
    p.push({k,1,get(t,r),r});f(f,j+1);
    p.hist.pop_back();p.coeff=q;
   }
  };
  fun(fun,z);p.hist.resize(u);p.coeff=s;
 };rec(rec,1,0);
}
vector<pair<PW,F>> ctensor(Module&C,int n,int b){
 vector<pair<PW,F>> ans;
 if(C.g.n>0){
  assert(n==3);
  PW path(b);
  auto rec=[&](auto&&f,const S&w,int y,int idx,F coeff)->void{
   if(!y){assert(w.empty()&&idx==0);ans.push_back({path,coeff});return;}
   auto&z=C.calc(Shape{S(1,char(y))},w,0);
   if(y==b)assert(z.d==1);
   for(auto&[step,ran]:z.ranges){
    path[y-1]={w,step.idx};
    for(int k=0;k<ran.second;k++)if(F t=z.e(ran.first+k,idx))
      f(f,step.w,y-1,k,mul(coeff,t));
   }
  };rec(rec,"",b,0,1);
  return ans;
 }
 PW p;
 auto rec=[&](auto&&f,int s,int r)->void{
  if(!r){if(!(s%n))ans.push_back({p,1});return;}
  for(int i=1;i<n;i++){p.push_back({"",i-1});f(f,s+i,r-1);p.pop_back();}
 };rec(rec,0,b);return ans;
}
vector<Vec> hook(Category&T,const S&u,const S&w,int b){
 int extra=sum(w)-sum(u)-b;
 vector<Vec>out;
 auto rec=[&](auto&&f,S v,S r,int j,int left)->void{
  if(!left){
   for(auto&a:T.edges(u,extra,v))out.push_back(tensor(a,single(v,r,0,-1)));
   return;
  }
  if(j<0)return;
  if(v[j]>get(v,j+1)&&v[j]>get(u,j)){
   S t=v;t[j]--;f(f,t,char(j)+r,j-1,left-1);
  }
  f(f,v,r,j-1,left);
 };rec(rec,w,"",int(w.size())-1,b);return out;
}
struct Part{
 vector<int> orders;
 vector<pair<PW,vector<F>>> weights;
 int scalar;
};
vector<Part> primitive(Category&T,const S&u,const S&w,int b,int&d){
 auto basis=hook(T,u,w,b);d=basis.size();if(!d)return {};
 vector<Part> all;
 int k=sum(w)-sum(u);
 for(auto&r:parts(k)){
  if(int(r.size())!=b)continue;
  Part t;t.scalar=1;
  vector<Vec> in=basis;
  int count=1;
  for(int j=0,l=0;j<b;j++){
   int c=r[b-1-j];
   count=(j&&c==t.orders.back())?count+1:1;
   t.scalar=m((I)t.scalar*c*inv(count));t.orders.push_back(c);
   l+=c;
   for(auto&v:in)for(int q=k-b+j-1;q>=l-1;q--)v=apply_swap(u,v,q);
  }
  PW path(b);
  auto rec=[&](auto&&rec,const S&v,int z,Vec q)->void{
   if(!z){
    if(v!=u)return;
    auto a=inv(dot(q,q));vector<F> vals;bool ok=false;
    for(auto&v:in){F h=m(dot(v,q)*a);ok|=bool(h);vals.push_back(h);}
    if(ok)t.weights.push_back({path,vals});return;
   }
   int g=t.orders[z-1];path[z-1]={v,0};
   for(auto&p:T.prev(v,g))if(fits(u,p)){
    auto&e=T.edges(p,g,v);assert(e.size()==1);
    rec(rec,p,z-1,tensor(e[0],q));
   }
  };rec(rec,w,b,Vec{{"",1}});
  if(!t.weights.empty())all.push_back(move(t));
 }
 return all;
}
void listout(vector<int>&ids){
 for(int i=0;i<int(ids.size());i++)cout<<(i?",":"")<<ids[i];
}
struct Basis{
 Chain ch; Mat v;
};
struct Products{
 Module C,T;
 bool relations=false;
 int n; map<pair<S,int>,Basis> results;
 map<tuple<S,S,int>,pair<int,vector<Part>>> tensors;
 map<pair<Shape,Shape>,Mat> comb;
 Products(int n,bool finite=false):C(finite?n:1-n),T(0),n(n){}
 pair<int,vector<Part>>&parts_for(const S&u,const S&w,int b){
  auto [it,fresh]=tensors.try_emplace({u,w,b});auto&z=it->second;
  if(fresh)z.second=primitive(T.g,u,w,b,z.first);
  return z;
 }
 Basis&calc(const S&w,int y){
  auto[it,fresh]=results.try_emplace({w,y});auto&res=it->second;if(!fresh)return res;
  int q=sum(w);
  if(!q){if(!y){res.ch=Chain(C,T,w,y);res.v=Mat::id(1);}return res;}
  if(y<2||y>q)return res;
  res.ch=Chain(C,T,w,y);if(!res.ch.d)return res;
  vector<Mat> blocks;int cols=0;
  for(int b=2;b<=min(y,n);b++){
   if(y-b==1)continue;
   if(relations&&((y==5&&b!=3)||(y==7&&b!=2)))continue;
   auto ct=ctensor(C,n,b);
   for(int k=b;k<=q-(y-b);k++){
    if(!y||((y==b)!=(k==q)))continue;
    for(auto&u:parts(q-k))if(fits(u,w)){
     int rows=0;bool ok=true;
     for(int j=0;j<(int)w.size();j++){
      rows+=w[j]>get(u,j);
      if(get(w,j+1)>get(u,j)+1)ok=false;
     }
     if(!ok||rows<b)continue;
     if(relations&&y==7&&!results.count({u,5}))continue;
     auto &[d,choices]=parts_for(u,w,b);if(!d||choices.empty())continue;
     auto&prev=calc(u,y-b);if(!prev.v.c)continue;
     int h=prev.v.c;
     Mat R(res.ch.d,h*d);
     for(auto&t:choices)for(auto&[src,a]:prev.ch.cells)addplans(src,t.orders,[&](const Shape&dst,const Plan&p){
      auto ctgt=res.ch.cells.find(dst);if(ctgt==res.ch.cells.end())return;
      auto c=ctgt->second;
      Transfer tg(T,p);
      vector<Mat> maps(d,Mat(c.t,a.t));
      for(auto&[pa,ws]:t.weights){
       auto&basis=tg.run(u,pa);
       for(int l=0;l<d;l++)if(ws[l])maps[l].put(0,0,basis,ws[l]);
      }
      if(all_of(maps.begin(),maps.end(),[](auto&m){return !m.nz();}))return;
      Transfer cg(C,p);
      Mat color(c.c,a.c);for(auto &[q,z]:ct)color.put(0,0,cg.run("",q),z);
      if(!color.nz())return;
      Mat z=prev.v.slice(a.offset,0,a.c*a.t,h);z.r=a.c;z.c=h*a.t;
      Mat v=color*z;v.r*=a.t;v.c=h;F f=mul(t.scalar,p.coeff);
      for(int l=0;l<d;l++)if(maps[l].nz())for(int g=0;g<c.c;g++)
       R.put(c.offset+g*c.t,l*h,maps[l]*v.slice(g*a.t,0,a.t,h),f);
     });
     if(R.nz()||(relations&&y==5)){cols+=R.c;blocks.push_back(move(R));}
    }
   }
  }
  Mat R(res.ch.d,cols);cols=0;
  for(auto&block:blocks){R.put(0,cols,block);cols+=block.c;}blocks.clear();
  if(relations&&y==5){res.v=move(R);return res;}
  auto m=R.trans();auto sel=rref(m,false);
  res.v=Mat(R.r,sel.rows.size());
  cout<<"{\"n\":"<<n<<",\"p\":"<<prime<<",\"diagram\":\""<<show(w)<<"\",\"Y\":"<<y<<",\"ambient\":"<<R.r<<",\"candidates\":"<<R.c<<",\"rank\":"<<res.v.c<<",\"det\":"<<sel.det<<",\"rows\":[";
  listout(sel.cols);cout<<"],\"cols\":[";listout(sel.rows);cout<<"]}"<<endl;
  for(int j=0;j<res.v.c;j++)for(int i=0;i<R.r;i++)res.v(i,j)=R(i,sel.rows[j]);
  if(q>=10)cerr<<show(w)<<" Y "<<y<<" ambient "<<R.r<<" x "<<cols<<" rank "<<res.v.c<<" MiB "<<rss()/1024<<" cpu "<<clock()<<"\n";
  return res;
 }
};
int main(int argc,char**argv){
 init_field(stoi(argv[1]));int n=stoi(argv[2]);assert(n==3||n==4);
 if(argc>=4&&string(argv[3])=="relations"){
  Products A(3),B(4);
  A.relations=B.relations=true;
  for(string label:{"521","422","421"}){
   S u;for(char c:label)u+=char(c-'0');
   shared.clear();auto&a=A.calc(u,5).v;shared.clear();auto&b=B.calc(u,5).v;assert(a.c==b.c);
   Mat k=ker(a);assert(!(a*k).nz());
   auto aux=a.trans();auto cert=rref(aux,false);
   cout<<"{\"n\":3,\"p\":"<<prime<<",\"diagram\":\""<<show(u)<<"\",\"Y\":5,\"ambient\":"<<a.r<<",\"candidates\":"<<a.c<<",\"rank\":"<<cert.rows.size()<<",\"det\":"<<cert.det<<",\"rows\":[";
   listout(cert.cols);cout<<"],\"cols\":[";listout(cert.rows);cout<<"]}"<<endl;
   cerr<<label<<" raw "<<a.c<<" rk "<<a.c-k.c<<" null "<<k.c<<"\n";
   b=b*k;
  }
  auto&ans=B.calc(argc==5?S{6,5,1}:S{5,5,2},7).v;
  cerr<<"joint "<<ans.c<<"\n";
  return 0;
 }
 if(argc==5&&string(argv[3])=="finite"){
  Products P(n,true);S w;for(char c:string(argv[4]))w+=char(c-'0');
  int y=show(w)=="552"?7:9;
  auto&b=P.calc(w,y);
  auto a=Chain(P.C,P.T,w,y-1);auto c=Chain(P.C,P.T,w,y+1);
  cerr<<"products ready "<<clock()<<"\n";
  auto in=differential(P.C,P.T,w,a,b.ch);cerr<<"incoming ready "<<clock()<<"\n";
  auto out=differential(P.C,P.T,w,b.ch,c);cerr<<"outgoing ready "<<clock()<<"\n";
  assert(!(out*b.v).nz()&&!(out*in).nz());
  Mat joined(b.ch.d,in.c+b.v.c);joined.put(0,0,in);joined.put(0,in.c,b.v);
  int i=rref(in,false).rows.size(),j=rref(out,false).rows.size();
  auto cert=rref(joined,false);
  cout<<"{\"diagram\":\""<<show(w)<<"\",\"p\":"<<prime<<",\"dim\":"<<b.ch.d<<",\"incoming\":"<<i<<",\"outgoing\":"<<j<<",\"joined\":"<<cert.rows.size()<<",\"det\":"<<cert.det<<",\"rows\":[";
  listout(cert.rows);cout<<"],\"cols\":[";listout(cert.cols);cout<<"]}"<<endl;
  cerr<<"h="<<b.ch.d-i-j<<" proper="<<cert.rows.size()-i<<" cpu "<<clock()<<"\n";
  return 0;
 }
 Products P(n);
 for(int ii=3;ii<argc;ii++){
  S w;for(auto a:string(argv[ii]))w+=char(a-'0');
  int total=0;
  for(int y=0;y<=sum(w);y++){
   auto&b=P.calc(w,y);total+=b.v.c;
  }
  cerr<<show(w)<<" total "<<total<<endl;
 }
}