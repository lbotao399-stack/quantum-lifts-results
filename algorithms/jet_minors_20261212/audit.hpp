#pragma once
#include "certificate.hpp"
// Independent lookup by enumerating the complete dihedral action on each trace.
// The origin indices supply every Koszul sign by inversion count.
namespace audit {
struct Piece{
  vector<int> data;
  int f;
};
pair<Word,int> orbit(const Word&w,int branch){
  vector<Piece> traces;
  int i=0,s=branch?signof(w.len()):1;
  while(i<w.len()){
    int j=i;while(!(w[j++]&128)){}
    if(j-i<2)return {{},0};
    Piece best{};int m=0;
    for(int flip=branch;flip<=(sympl?1:branch);flip++)for(int k=0;k<j-i;k++){
      vector<int> pos;Piece x{};int u=sympl&&flip?signof(j-i):1;
      for(int t=0;t<j-i;t++){
        int r=(k+t)%(j-i);int h=flip?j-1-r:i+r;
        for(int z:pos)if(z>h&&odd(w[z])&&odd(w[h]))u=-u;
        x.data.push_back(w[h]&127);pos.push_back(h);x.f+=odd(w[h]);
      }
      if(best.data.empty()||x.data<best.data){best=x;m=u;}
      else if(x.data==best.data&&m!=u)m=0;
    }
    best.data.back()|=128;s*=m;
    for(auto&t:traces)if(t.f*best.f%2){
      if(best.data==t.data)return {{},0};
      if(best.data<t.data)s=-s;
    }
    traces.push_back(best);i=j;
  }
  sort(traces.begin(),traces.end(),[](auto&x,auto&y){return x.data<y.data;});
  Word v;i=0;for(auto&t:traces)for(int a:t.data)v[i++]=a;
  return {v,s};
}
pair<Word,int> key(Word w,int parity){
  auto [x,t]=orbit(w,0);
  if(!t||sympl)return {x,t};
  auto [z,u]=orbit(w,1);
  if(z<x)return {z,u*parity};
  return {x,(z==x&&u*parity!=t)?0:t};
}
Row boundary(const Sector&target,Word w,bool stable){
  Dense v(stable?target.stable.size():target.nat);
  int before=w.ferm();
  for(int i=w.len()-1;i>=0;i--){
    int raw=w[i]&127;before-=odd(raw);
    for(int right=1;right<raw;right++){
       if((right&1)>(raw&1)||((right>>1)&7)>((raw>>1)&7))continue;
       int left=raw-right;
       Word b;
       for(int j=0;j<i;j++)b[j]=w[j];
       b[i]=left;b[i+1]=right+(w[i]&128);
       for(int j=i+1;j<w.len();j++)b[j+1]=w[j];
       auto [x,s]=key(b,target.parity);
       if(!s)continue;
       // t_total + (1 - t_left)t_right equals t_left on this face.
       s*=signof(before+(left&1));
       for(auto [j,a]:target.spin[target.id(x)]){
         if(stable)v.add(j,s*a);
         else v.add(target.reduce[j],s*a);
       }
    }
  }
  return v.take();
}
// Determinant of the transpose, using a different pivot rule and no
// row normalization. Signed swaps are included in the returned residue.
int transpose_det(vector<vector<int>>&matrix){
  int n=matrix.size();int det=1;
  for(int i=0;i<n;i++){
    int j=n-1;while(j>=i&&!red(matrix[j][i]))--j;
    if(j<i)return 0;
    if(i!=j){swap(matrix[i],matrix[j]);det=prime-det;}
    int p=red(matrix[i][i]);det=red(num(det)*p);int scale=inv(p);
    for(int k=i+1;k<n;k++)matrix[i][k]=red(matrix[i][k]);
    for(int l=i+1;l<n;l++){
      int h=red(matrix[l][i]);if(!h)continue;
      int t=red(-num(h)*scale);
      int* __restrict__ u=matrix[l].data();
      const int* __restrict__ v=matrix[i].data();
      if(prime==251){
        for(int k=i+1;k<n;k++)u[k]+=t*v[k];
      }else{
        for(int k=i+1;k<n;k++)if(v[k])u[k]=red(u[k]+num(t)*v[k]);
      }
    }
  }
  return det;
}
// Transposed sparse check of a selected minor, with reversed row order.
int sparse_det(const vector<Row>&columns,const vector<int>&rows,int size){
  int n=rows.size();assert(columns.size()==rows.size());
  vector<int> index(size,-1);
  for(int i=0;i<n;i++)index[rows[i]]=i;
  vector<Row> tr(n);
  for(int j=0;j<n;j++)for(auto [k,x]:columns[j])if(index[k]>=0)tr[index[k]].push_back({j,x});
  int answer=1;
  // Columns of the transpose are inserted in reverse. This elimination
  // has its own modular workspace, independent of Span.
  vector<Row> piv(n);vector<int> order;
  vector<num> d(n);
  for(int i=n-1;i>=0;i--){
    for(auto [j,x]:tr[i])d[j]=x;
    int lead=-1;
    for(int j=0;j<n;j++){
       int x=red(d[j]);d[j]=0;
       if(!x)continue;
       if(piv[j].empty()){
          lead=j;answer=red(num(answer)*x);int a=inv(x);
          for(int k=j;k<n;k++){
             int y=k==j?1:red(num(a)*red(d[k]));
             if(y)piv[j].push_back({k,y});
             d[k]=0;
          }
          break;
       }
       for(size_t k=1;k<piv[j].size();k++){
         auto [l,y]=piv[j][k];d[l]-=num(x)*y;
       }
    }
    if(lead<0)return 0;
    for(int h:order)if(h>lead)answer=prime-answer;
    order.push_back(lead);
  }
  return red(answer*signof(n*(n-1)/2));
}
}
