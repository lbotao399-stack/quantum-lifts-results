#pragma once
#include "cartan.hpp"
#include "sector.hpp"
struct Factors{
  map<pair<Charge,int>,int> dims;
  map<pair<Charge,int>,pair<int,int>> coho;
  int dimension(Charge c,int s){
    if(!c.ok())return 0;
    auto [it,fresh]=dims.emplace(make_pair(c,s),0);
    if(fresh)for(auto [k,n]:dimensions(c,s))it->second+=n;
    return it->second;
  }
  pair<int,int> bound(Charge c,int s){
    auto [it,fresh]=coho.emplace(make_pair(c,s),pair<int,int>{});
    if(!fresh)return it->second;
    int m=dimension(c,s);
    if(!m)return it->second;
    Sector p(c-Charge{0,0,0,1},s),q(c,s),r(c+Charge{0,0,0,1},s);
    p.build();q.build();r.build();
    Span in(m),out(r.nat);
    for(auto&w:p.finite)in.push(q.diff(w));
    for(auto&w:q.finite)out.push(r.diff(w));
    int hi=m-in.rank-out.rank;
    int lo=s!=signof(c.y)?0:cartan::weight(c.y,c.t,c.a,c.b)-cartan::weight(c.y,c.t,c.a+1,c.b-1);
    if(lo>hi||lo<0){cerr<<"bad "<<c.y<<" "<<c.a<<" "<<c.b<<" "<<c.t<<" "<<s<<" "<<hi<<" "<<lo<<endl;abort();}
    return it->second={lo,hi};
  }
  int raw=0,retained=0,live=0;
  void make(ostream&log){
    for(int n=2;n<=3;n++)for(int f=0;f<=3;f++)for(int d=0;d<=8;d++)
    for(int s=d%2;s<=min(d,8-d);s+=2)for(int t:{1,-1}){
      Charge l{(d+s)/2,(d-s)/2,f,n},r{(8-d+s)/2,(8-d-s)/2,3-f,7-n};
      raw++;
      int p=dimension(l,t),q=dimension(r,-t);
      log<<"factor "<<n<<" "<<f<<" "<<l.a<<" "<<l.b<<" "<<t<<" "<<p<<" "<<q;
      if(p&&q){
        retained++;
        auto [lx,hx]=bound(l,t);auto [ly,hy]=bound(r,-t);
        if(hx&&hy){assert(lx==hx&&ly==hy); live++;}
        log<<" "<<lx<<" "<<hx<<" "<<ly<<" "<<hy;
      }
      log<<'\n';
    }
  }
};
