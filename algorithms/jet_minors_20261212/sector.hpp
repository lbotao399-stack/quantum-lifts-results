#pragma once
#include "dimensions.hpp"
struct Tile{
 int order[4];
 int ends;
 int flips;
 int sign;
};
vector<Tile> tiles(){
 vector<Tile>b;
 array<int,4> p{0,1,2,3};
 do{
   int seen=0,skip=0,t=0;
   Tile h{};h.sign=1;
   for(int i=0;i<4;i++)if(!(seen>>i&1)){
      h.sign=-h.sign;skip|=1<<t;int j=i;
      do{seen|=1<<j;h.order[t++]=j;j=p[j];}while(i!=j);
      h.ends|=1<<(t-1);
   }
   for(h.flips=0;h.flips<(sympl?16:1);h.flips++)if(!(h.flips&skip))b.push_back(h);
 }while(next_permutation(p.begin(),p.end()));
 assert(b.size()==(sympl?105:24));
 return b;
}
struct PathData{
 array<Word,4> paths;
 Word extra;
 string encode_all()const{string a=encode(extra);for(auto&x:paths)a+="/"+encode(x);return a;}
};
template<class F>void emit(const PathData&h,int y,int par,F&&fn){
 static const vector<Tile>T=tiles();
 int p[4],n[4],d[4],off=h.extra.len();
 for(int i=0;i<4;i++){
  n[i]=h.paths[i].len();
  int f=h.paths[i].ferm();p[i]=f&1;d[i]=signof(n[i]+f*(f-1)/2);
 }
 for(auto&t:T){
   int s=t.sign;Word a=h.extra;int m=off;
   for(int j=0;j<4;j++){
     int k=t.order[j];
     for(int l=0;l<j;l++)if(t.order[l]>k&&p[t.order[l]]&&p[k])s=-s;
     if(t.flips>>j&1){s*=d[k];for(int i=n[k]-1;i>=0;i--)a[m++]=h.paths[k][i];}
     else{memcpy(&a[m],h.paths[k].w.data(),n[k]);m+=n[k];}
     if(t.ends>>j&1)a[m-1]|=128;
   }
   assert(m==y);
   s*=canon(a,y,par);if(s)fn(a,s);
 }
}
using Table=unordered_map<Word,int,HashWord>;
struct Sector{
 Charge c;int parity;
 vector<Word> words,stable,finite,upper;
 Table ids;
 vector<Row> spin,reduce;
 vector<int> spin_index,subset,lower_piv;
 vector<PathData> identities;
 vector<Row> identity_rows;
 vector<int> rel_pivots;
 int nat=0;
 map<Skeleton,int> need;
 int tried=0;
 Sector(Charge q,int s):c(q),parity(s){
   if(!c.ok())return;
   auto dims=dimensions(q,s);
   for(auto [k,n]:dims){nat+=n;need[k]=-n;}
   words=enumerate(c,s);ids.reserve(words.size()*3/2);
   for(int i=0;i<(int)words.size();i++)ids.emplace(words[i],i);
   upper=enumerate(c+Charge{1,-1,0,0},s);
   Dense v(words.size());Span a(words.size());
   for(auto &w:upper){
     ladder(w,q.y,s,false,[&](Word u,int x){v.add(id(u),x);});
     int z=a.push(v.take());assert(z>=0);
   }
   lower_piv=a.lead;spin=a.quotient();spin_index=a.free_cols();
   for(int i:spin_index){stable.push_back(words[i]);need[skeleton(words[i])]++;}
   for(auto [_,n]:need)assert(n>=0);
 }
 int id(const Word&w)const{auto it=ids.find(w);assert(it!=ids.end());return it->second;}
 bool project_rel(Span&v,Dense&d,const PathData&h){
   tried++;
   emit(h,c.y,parity,[&](const Word&w,int s){d.add(spin[id(w)],s);});
   Row x=d.take();if(x.empty())return false;
   int j=v.push(x,identities.size());if(j<0)return false;
   identities.push_back(h);identity_rows.push_back(move(x));rel_pivots.push_back(j);return true;
 }
 void build(){
   Span v(stable.size());Dense d(stable.size());int stop=stable.size()-nat;
   auto t=now();int minlen=sympl?2:1;
   if(stop>0){
    auto paths=traces(c,c.y-3*minlen,true);
    if(!sympl){
      uint64_t state=31415926;
      for(size_t n=paths.size();n>1;n--){state^=state<<13;state^=state>>7;state^=state<<17;swap(paths[n-1],paths[state%n]);}
    }
    map<Charge,vector<int>> cache;
    map<Charge,vector<Word>> extras;
    PathData h;
    auto gen=[&](auto&&gen,Charge q,int at,int index,Skeleton s)->void{
      if(v.rank==stop)return;
      if(at==4){
        auto [it,init]=extras.emplace(q,vector<Word>());
        if(init)it->second=enumerate(q,0);
        for(auto&w:it->second){
          auto &n=need[s+skeleton(w)];if(n<=0)continue;
          h.extra=w;
          if(project_rel(v,d,h))n--;
        }
        return;
      }
      auto [it,init]=cache.emplace(q,vector<int>());
      if(init)for(int j=0;j<(int)paths.size();j++)if((q-paths[j].c).ok())it->second.push_back(j);
      auto&r=it->second;
      for(auto x=lower_bound(r.begin(),r.end(),index);x!=r.end();++x){
        int j=*x;auto&path=paths[j];auto z=q-path.c;
        if(z.y<(3-at)*minlen||((at==3)&&z.y==1))continue;
        h.paths[at]=path.x;
        gen(gen,z,at+1,j+path.isodd,s+skeleton(path.x));
        if(v.rank==stop)return;
      }
    };
    gen(gen,c,0,0,0);
   }
   if(v.rank!=stop){cerr<<"gap "<<c.y<<" "<<v.rank<<" "<<stop<<endl;abort();}
   subset=v.free_cols();for(int j:subset)finite.push_back(stable[j]);
   reduce=v.quotient();
   assert(nat==(int)finite.size());
 }
 Row diff(Word w,bool st=false)const{
    Dense v(st?stable.size():nat);
    variation(w,c.y-1,parity,[&](Word x,int s){
       auto &z=spin[id(x)];
       if(st)v.add(z,s);else for(auto [j,a]:z)v.add(reduce[j],s*a);
    });return v.take();
 }
};
