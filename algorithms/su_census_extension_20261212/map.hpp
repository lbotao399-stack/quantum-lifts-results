#pragma once
#include "frames.hpp"
struct Event{
 int k,side; // -1 source split, +1 target insertion, 0 regular
 int cr,tr; // colour, Taylor rows
};
struct Node{
 Shape a,b;
 vector<int> active;
 Event e;
};
void append(Shape&s,int k,int row){
 s.resize(k); s.back()=plusbox(s.back(),row);
}
struct Plan{
 int i,j,k;
 F coeff;
 vector<Node> hist;
 Plan(int i,int j):i(i),j(j),k(i+j),coeff(1),hist(1){}
 void push(Event e){
  Node nd=hist.back();nd.e=e;
  if(e.side!=1)append(nd.a,e.k,e.tr);
  if(e.side!=-1)append(nd.b,e.k,e.tr);
  if(e.side==1)nd.active.push_back(e.k);
  if(e.side==-1){
   assert(nd.active==vector<int>({i,j}));nd.active.clear();
  }
  if(!e.side&&nd.active.size()%2==1)coeff=m(-coeff);
  if(e.side){
   auto&s=(e.side==-1?nd.a:nd.b).back();
   if(accumulate(s.begin()+e.tr+1,s.end(),0)&1)coeff=m(-coeff);
   if(e.side==1)coeff=m((I)coeff*dim_syt(minusbox(s,e.tr))%prime*inv(dim_syt(s)%prime));
   if(e.side==-1){
    int pos=0;for(auto&v:nd.a)pos+=sum(v);
    coeff=m((pos&1?1:-1)*coeff*sum(s));
    if(i==j)coeff=mul(coeff,inv(2));
   }
  }
  hist.push_back(move(nd));
 }
};
template<class Act>void plans(const Shape&a,Act act){
 for(int k=2;k<=(int)a.size();k++)for(int cut:corners(a[k-1]))for(int i=1;i<=k/2;i++){
  int j=k-i;
  for(int first:adders(a[i-1]))for(int second:adders(j==i?plusbox(a[i-1],first):a[j-1])){
   Plan p(i,j);
   for(int r=1;r<=(int)a.size();r++){
    S u=r==k?minusbox(a[r-1],cut):a[r-1];
    for(int s=0;s<(int)u.size();s++)for(int c=0;c<u[s];c++)p.push({r,0,c,s});
    if(r==i)p.push({i,1,get(u,first),first});
    if(r==j)p.push({j,1,get(u,second)+int(i==j&&first==second),second});
    if(r==k)p.push({k,-1,get(u,cut),cut});
   }
   assert(p.hist.back().a==a);act(p.hist.back().b,p);
  }
 }
}

struct Memo {
 using Key=tuple<int,S,vector<Step>>;
 map<tuple<int,int,int,int,int>,int> trie;
 map<Key,Mat> cache;
 size_t bytes=0;
 void clear(){trie.clear();cache.clear();bytes=0;}
 int next(int parent,Event e){return trie.try_emplace({parent,e.k,e.side,e.cr,e.tr},int(trie.size()+1)).first->second;}
};
Memo shared;
struct Transfer{
 Module&L;
 vector<Node> h;
 using Pathway=vector<Step>;
 using Key=tuple<int,S,Pathway>;
 Memo own;
 Memo&memo;
 vector<int> index;
 int i,j;
 Transfer(Module&L,const Plan&p):L(L),h(p.hist),memo(L.g.n?shared:own),i(p.i),j(p.j){
  if(memo.bytes>480000000)memo.clear();
  index.push_back(0);
  for(int a=1;a<(int)h.size();a++)index.push_back(memo.next(index.back(),h[a].e));
  if(L.g.n)for(auto&v:h){v.a=tc(v.a);v.b=tc(v.b);}
 }
 Mat run(S w){return rec(h.size()-1,w,{});}
 const Mat&run(const S&w,const Pathway&p){return rec(h.size()-1,w,p);}
 const Mat&rec(int z,const S&w,const Pathway&active){
  auto [it,fresh]=memo.cache.try_emplace({index[z],w,active});Mat&r=it->second;if(!fresh)return r;
  if(!z){assert(w.empty()&&active.empty());r=Mat::id(1);return r;}
  auto &[A,B,act,e]=h[z];assert(active.size()==act.size());
  int k=e.k,slot=L.g.n?e.cr:e.tr;
  const S&t=active.empty()?w:active.back().w;
  int x=L.dim(A,w),y=L.dim(B,t);
  memo.bytes+=200+size_t(x)*y*2;
  if(A==B&&active.empty()){r=Mat::id(x);return r;}
  r=Mat(y,x);if(!x||!y)return r;
  if(e.side==1){
   auto&target=L.calc(B,t,slot);
   Pathway path=active;
   int b=path.back().idx;path.pop_back();
   S v=path.empty()?w:path.back().w;
   auto f=target.ranges.find({v,b});if(f==target.ranges.end())return r;
   auto [l,n]=f->second;
   r=target.p.slice(0,l,y,n)*rec(z-1,w,path);return r;
  }
  auto&source=L.calc(A,w,slot);
  if(e.side==-1){
   assert(active.empty());
   for(auto &[pre,ran]:source.ranges){
    auto [l,n]=ran;
    auto&local=L.g.split(pre.w,i,j,w);Mat a(y,n);
    for(int b=0;b<(int)local.dst.size();b++)if(F u=local.op(b,pre.idx)){
     auto&p=local.dst[b];a.put(0,0,rec(z-1,pre.w,{p.first,p.second}),u);
    }
    r.put(0,0,a*source.e.slice(l,0,n,x));
   }
   return r;
  }
  auto&target=L.calc(B,t,slot);
  for(auto &[pre,ran]:source.ranges){
   auto [l,n]=ran;
   map<Step,Mat> sums;
   auto move_right=[&](auto&&self,Pathway&path,Step last,F scalar)->void{
    auto q=path.size();const S&v=path.empty()?pre.w:path.back().w;
    if(q==active.size()){
     Step key{v,last.idx};
     auto kt=target.ranges.find(key);if(kt==target.ranges.end())return;
     auto [g,size]=kt->second;
     auto [s,fresh]=sums.try_emplace(key,size,n);
     s->second.put(0,0,rec(z-1,pre.w,path),scalar);
     return;
    }
    auto&loc=L.g.swap2(v,k,act[q],active[q].w);
    auto c=find_if(loc.src.begin(),loc.src.end(),[&](auto&o){return o.first==last&&o.second==active[q];})-loc.src.begin();
    assert(c<(long)loc.src.size());
    for(int b=0;b<(int)loc.dst.size();b++)if(F u=loc.op(b,c)){
     path.push_back(loc.dst[b].first);
     self(self,path,loc.dst[b].second,mul(scalar,u));
     path.pop_back();
    }
   };
   Pathway p;p.reserve(2);move_right(move_right,p,{w,pre.idx},1);
   if(sums.empty())continue;
   Mat combine(y,n);
   for(auto &[key,part]:sums){
    auto [j,d]=target.ranges.at(key);
    combine.put(0,0,target.p.slice(0,j,y,d)*part);
   }
   r.put(0,0,combine*source.e.slice(l,0,n,x));
  }
  return r;
 }
};
struct Cell{int offset,c,t;};
struct Chain{
 map<Shape,Cell> cells;
 int d=0;
 Chain()=default;
 Chain(Module&C,Module&T,S W,int y){
  for(auto&b:allsh(sum(W),y)){
   int t=T.dim(b,W);if(!t)continue;
   int c=C.dim(tc(b),"");if(!c)continue;
   cells.emplace(b,Cell{d,c,t});d+=c*t;
  }
 }
};
void tensor_put(Mat&out,int i,int j,const Mat&a,const Mat&b,int s){
 for(int r=0;r<a.r;r++)for(int c=0;c<a.c;c++)if(a(r,c))out.put(i+r*b.r,j+c*b.c,b,mul(s,a(r,c)));
}
Mat differential(Module&C,Module&T,S W,const Chain&src,const Chain&dst){
 Mat op(dst.d,src.d);
 for(auto &[a,x]:src.cells)plans(a,[&](const Shape&b,const Plan&p){
  auto it=dst.cells.find(b);if(it==dst.cells.end())return;
  auto y=it->second;
  Mat t=Transfer(T,p).run(W);if(!t.nz())return;
  Mat c=Transfer(C,p).run("");
  assert(c.r==y.c&&c.c==x.c&&t.r==y.t&&t.c==x.t);
  tensor_put(op,y.offset,x.offset,c,t,p.coeff);
 });
 return op;
}