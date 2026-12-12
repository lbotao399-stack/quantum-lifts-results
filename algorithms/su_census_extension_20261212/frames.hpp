#pragma once
#include "basis.hpp"
using Shape=vector<S>;
string fmt(const Shape&b){string r;for(const S&s:b)r+=show(s)+".";return r;}
Shape normalize(Shape a){while(a.size()&&a.back().empty())a.pop_back();return a;}
Shape pop(Shape a,int row){a.back()=minusbox(a.back(),row);return normalize(a);}
Shape tc(Shape a){for(auto &s:a)s=conj(s);return a;}
int canonrow(const Shape&a){return int(a.back().size())-1;}
bool fits(const S&s,const S&t){if(s.size()>t.size())return false;for(int i=0;i<(int)s.size();i++)if(s[i]>t[i])return false;return true;}
struct Frame{int d=0;Mat e,p;map<Step,pair<int,int>> ranges;};
struct Dims{
 int d=0;map<Step,pair<int,int>> ranges;
 void grow(S w,int i,int dim){assert(dim>0);ranges[Step{w,i}]={d,dim};d+=dim;}
};
struct Block{S left;int old,n,start;}; 
struct Module{
 Category g;
 map<tuple<Shape,S,int>,Frame> base;
 int peak=0;long long n2=0;
 Module(int n):g(n){}
 int dim(const Shape &sh,const S&w){
  if(!sh.size())return w.empty();
  if(g.n){int h=0;for(auto&v:sh)h+=sum(v);int t=sum(w)/g.n;for(int v:w)h-=max(v-t,0);if(h<0)return 0;}
  if(!g.n&&sh.size()==1)return int(sh[0]==w);
  return calc(sh,w,canonrow(sh)).d;
 }
 Dims expand(const Shape &sh,S w,int k){
  Dims d;
  for(auto a:g.prev(w,k)){
   int h=dim(sh,a);if(!h)continue;
   for(int j=0;j<(int)g.edges(a,k,w).size();j++)d.grow(a,j,h);
  }
  return d;
 }
 Mat swapblock(const S&w,const Shape&sh,const Dims&X,const Shape&out,const Dims&Y,
               int sr,int tr){
  int k=sh.size();
  assert(sh.size()==out.size() && pop(sh,sr)==pop(out,tr));
  Mat a(Y.d,X.d);
  for(auto &[left,lr]:X.ranges){
   auto&f=calc(sh,left.w,sr);
   auto [xo,xn]=lr;assert(xn==f.d);
   for(auto &[prev,pv]:f.ranges){
    auto&u=g.swap2(prev.w,k,k,w);
    Path path{{left.w,prev.idx},{w,left.idx}};
    auto id=find_if(u.src.begin(),u.src.end(),[&](auto &x){return x.first==path.first&&x.second==path.second;})-u.src.begin();assert(id<(long)u.src.size());
    for(int z=0;z<(int)u.dst.size();z++)if(int s=u.op(z,id)){
     auto pt=u.dst[z];
     Step right{pt.first.w,pt.second.idx};
     auto jt=Y.ranges.find(right);if(jt==Y.ranges.end())continue;
     auto [yo,yn]=jt->second;
     auto&t=calc(out,right.w,tr);assert(yn==t.d);
     auto [j,h]=t.ranges.at({prev.w,pt.first.idx});assert(h==pv.second);
     a.put(yo,xo,t.p.slice(0,j,yn,h)*f.e.slice(pv.first,0,h,xn),s);
    }
   }
  }
  return a;
 }
 Frame&calc(const Shape &sh,S w,int row){
  auto [it,fresh]=base.try_emplace({sh,w,row});auto&ans=it->second;if(!fresh)return ans;
  const S&s=sh.back();int k=sh.size();
  if(!g.n&&k==1&&w!=s)return ans;
  if(!g.n&&!fits(sh[0],w))return ans;
  int r=canonrow(sh);
  if(row!=r){
   auto&orig=calc(sh,w,r);if(!orig.d)return ans;
   Shape a=pop(sh,r),b=pop(sh,row);
   auto X=expand(a,w,k), Y=expand(b,w,k);
   int d=(s[r]-r)-(s[row]-row); F den=inv(off(d));
   ans.e=swapblock(w,a,X,b,Y,row,r)*orig.e;
   ans.p=orig.p*swapblock(w,b,Y,a,X,r,row);
   ans.e.scale(den);ans.p.scale(den);ans.d=orig.d;ans.ranges=Y.ranges;
   assert(ans.p*ans.e==Mat::id(ans.d));n2+=2LL*ans.e.v.size();return ans;
  }
  auto sh0=pop(sh,row);
  Dims X=expand(sh0,w,k);
  if(!X.d)return ans;
  peak=max(peak,X.d);
  if(X.d>5000){cerr<<"large "<<fmt(sh)<<" "<<show(w)<<" "<<X.d<<" "<<clock()<<"\n"; if(X.d>20000)abort();}
  ans.ranges=X.ranges;
  if(sum(s)==1||(!g.n&&k==1)){
   ans.d=X.d;ans.e=ans.p=Mat::id(X.d);n2+=2LL*X.d*X.d;return ans;
  }
  int prev=canonrow(sh0);
  int d=s[row]-row-sh0.back()[prev]+prev;
  Mat op=swapblock(w,sh0,X,sh0,X,prev,prev);
  for(int i=0;i<X.d;i++)op(i,i)=m(op(i,i)-axial(d));
  Mat e=ker(op);if(!e.c)return ans;
  Mat a=ker(op.trans()).trans();
  assert(a.r==e.c);
  ans.d=e.c;
  ans.p=inverse(a*e)*a;
  ans.e=move(e);n2+=2LL*ans.e.v.size();return ans;
 }
};
vector<Shape> allsh(int q,int y,int k=1){
 if(!y)return q?vector<Shape>{}:vector<Shape>{Shape(k-1)};
 if(k*y>q||q<1)return {};
 vector<Shape> ans;
 for(int a=0;a<=y;a++){
  auto rest=allsh(q-k*a,y-a,k+1);
  if(rest.empty())continue;
  for(auto&t:parts(a))for(auto u:rest){u[k-1]=t;ans.push_back(u);}
 }
 return ans;
}
