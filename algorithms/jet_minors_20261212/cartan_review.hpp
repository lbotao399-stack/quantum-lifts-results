#pragma once
#include "audit.hpp"
namespace audit {
int sorted(Word&w,int n){
  int s=1;
  for(int i=0;i<n;i++)for(int j=0;j<i;j++)if(odd(w[i])&&odd(w[j])){
    if(w[i]==w[j])return 0;
    if(w[i]<w[j])s=-s;
  }
  for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)if(w[j]<w[i])swap(w[i],w[j]);
  return s;
}
void check_lift(const Diagonal&d){
  Dense v(d.n);
  for(auto w:d.parents){
    int n=w.len();
    for(int i=0;i<n;i++)if((w[i]&(sympl?63:127))>=16){
       auto z=w;z[i]-=14;int s=sorted(z,n);
       if(s)v.add(d.lift.at(d.ids.at(z)),s*(1+bof(w[i])));
    }
    assert(v.take().empty());
  }
}
void check_singlet(const Poly&p){
  unordered_map<Word,Wide,HashWord> m;
  for(auto [key,t]:p){
    Word x;
    for(int i=0;i<7;i++)x[i]=key>>(8*i);
    assert(sorted(x,7)==1);
    for(int i=0;i<7;i++)if(bof(x[i])){
       auto z=x;z[i]+=14;int s=sorted(z,7);
       if(s)m[z]+=Wide(t)*s*(1+aof(x[i]));
    }
  }
  for(auto [k,x]:m)assert(x==0);
}
Row literal(const Word&w,const Diagonal&d){
  Dense v(d.n);
  // Sum over all choices of two independent diagonal entries, then
  // contract each trace with the diagonal traceless tensor.
  int n=w.len();assert(n==7&&!sympl);
  for(int mask=0;mask<(1<<n);mask++){
    Word z;int a=1,b=1,c=1,s=1;
    for(int j=0;j<n;j++){
       int u=(mask>>j)&1;
       z[j]=(w[j]&127)+128*u;
       a*=1-u;b*=u;c=-c;
       if(w[j]&128){s*=a+b+c;a=b=c=1;}
    }
    if(!s)continue;
    s*=sorted(z,n);
    if(s){
      auto j=d.ids.find(z);
      // Terms may cancel inside a trace with repeated fermions.
      if(j!=d.ids.end())v.add(d.lift[j->second],s);
    }
  }
  return v.take();
}
}
