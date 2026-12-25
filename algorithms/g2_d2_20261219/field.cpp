#define ACCELERATE_NEW_LAPACK
#if defined(__APPLE__)
#include <Accelerate/Accelerate.h>
#else
#include <cblas.h>
#endif
#include <algorithm>
#include <numeric>
#include <iostream>
#include <cstdint>
#include <cmath>
#include <vector>
#include <cassert>
#ifndef PRIME
#define PRIME 251
#endif
using namespace std;
constexpr int p=PRIME;
static_assert(p<4000);
constexpr int inner=min(1024,16000000/((p/2)*(p/2)));
constexpr int width=min(128,inner);
inline int mul(int a,int b){return a*b%p;}
inline int power(int a,int e){int u=1;for(;e;e/=2){if(e&1)u=mul(u,a);a=mul(a,a);}return u;}
inline float red(float x){
  // Binary32 products here use integer data, with |x| <= 16,000,000+p.
  float y=x-std::nearbyintf(x*(1.f/p))*p;
  y=y>p/2?y-p:y;return y<-(p/2)?y+p:y;
}
inline void cut(float *x,int n){
 #pragma clang loop vectorize(enable)
 for(int i=0;i<n;i++)x[i]=red(x[i]);
}
void mm(int m,int k,int n,const float *a,int sa,const float *b,int sb,float *c,int sc,int alpha,int beta){
 if(!m||!n||!k)return;
 for(int l=0;l<k;l+=inner){
   cblas_sgemm(CblasRowMajor,CblasNoTrans,CblasNoTrans,m,n,min(k-l,inner),alpha,a+l,sa,b+(size_t)l*sb,sb,(l?1:beta),c,sc);
   for(int i=0;i<m;i++)cut(c+(size_t)i*sc,n);
 }
}
extern "C" void product(int m,int k,int n,const float *a,const float *b,float *c){
 mm(m,k,n,a,k,b,n,c,n,1,0);
}
extern "C" int rref(int m,int n,int stop,float *M,int *rows,int *cols,int all){
 int rank=0;
 iota(rows,rows+m,0);
 vector<float> a((size_t)m*width),b((size_t)width*n);
 vector<int> ids(width),cur(width);
 for(int j=0;j<stop&&rank<m;j+=width){
    int w=min(stop-j,width),first=rank,lo=all?0:first;
    for(int i=lo;i<m;i++)copy_n(M+(size_t)i*n+j,w,a.data()+i*width);
    for(int k=0;k<w && rank<m;k++){
       int r=rank;
       while(r<m&&!a[r*width+k])r++;
       if(r==m)continue;
       float *v=a.data()+rank*width;
       if(r!=rank){
          swap(rows[r],rows[rank]);
          swap_ranges(v,v+w,a.data()+r*width);
          swap_ranges(M+(size_t)rank*n+j,M+(size_t)(rank+1)*n,M+(size_t)r*n+j);
       }
       cols[rank]=j+k;
       // Gauss-Jordan update on the panel with inverse factors stored in the pivot columns.
       int u=power(int(v[k]),p-2);
       v[k]=1;
       for(int t=0;t<w;t++)v[t]=red(v[t]*u);
       for(int i=lo;i<m;i++)if(i!=rank){
          float *z=a.data()+i*width;
          float e=z[k];if(!e)continue;
          z[k]=0;
          #pragma clang loop vectorize(enable)
          for(int t=0;t<w;t++)z[t]=red(z[t]-e*v[t]);
       }
       rank++;
    }
    if(rank==first)continue;
    int d=rank-first;
    for(int k=0;k<d;k++)copy_n(M+(size_t)(first+k)*n+j,n-j,b.data()+(size_t)k*(n-j));
    for(int i=lo;i<m;i++){
       float *z=a.data()+i*width;
       for(int k=0;k<d;k++)z[k]=z[cols[first+k]-j];
       if(i>=first&&i<rank)z[i-first]-=1;
    }
    // Handle exceptional -126 coefficient by reducing it before a long panel.
    for(int i=first;i<rank;i++)a[i*width+i-first]=red(a[i*width+i-first]);
    mm(m-lo,d,n-j,a.data()+lo*width,width,b.data(),n-j,M+(size_t)lo*n+j,n,1,1);
 }
 return rank;
}
#include <fstream>
#include <ctime>
using s8=int8_t;
using Int=ptrdiff_t;
static_assert(p==251);
extern "C" void update(int m,int k,int n,const s8* A,const s8* B,s8* C,int alpha,int beta){
  const int tile=2048;
  if(!m||!k||!n)return;
  // Retain B if short, otherwise restrict columns on each pass.
  vector<float> a(min(m,tile)*inner),b(min(n,tile)*k),c(min(m,tile)*min(n,tile));
  for(int j=0;j<n;j+=tile){
   int y=min(tile,n-j);
   for(int r=0;r<k;r++){
     const s8 *u=B+Int(r)*n+j;
     for(int v=0;v<y;v++)b[r*y+v]=u[v];
   }
   for(int i=0;i<m;i+=tile){
     int x=min(tile,m-i);
     if(beta)for(int r=0;r<x;r++){
       const s8 *u=C+Int(r+i)*n+j;
       for(int v=0;v<y;v++)c[r*y+v]=u[v];
     }
     for(int l=0;l<k;l+=inner){
       int w=min(inner,k-l);
       for(int r=0;r<x;r++){
          const s8 *u=A+Int(i+r)*k+l;
          for(int v=0;v<w;v++)a[r*w+v]=u[v];
       }
       cblas_sgemm(CblasRowMajor,CblasNoTrans,CblasNoTrans,x,y,w,alpha,a.data(),w,b.data()+l*y,y,(l?1:beta),c.data(),y);
       cut(c.data(),x*y);
     }
     for(int r=0;r<x;r++){
        s8 *u=C+Int(r+i)*n+j;
        for(int v=0;v<y;v++)u[v]=(int)c[r*y+v];
     }
   }
  }
}
struct Piece{
 int y,x,m,n,a,b;
 vector<s8> A,B;
};
struct Data{
 int m,n;
 vector<Piece> items;
 explicit Data(const char *f){
   ifstream fs(f,ios::binary);
   int g[6];fs.read((char*)g,8);assert(fs);
   m=g[0];n=g[1];
   while(fs.read((char*)g,24)){
     Piece M{g[0],g[1],g[2],g[3],g[4],g[5]};
     M.A.resize(M.m*M.n);M.B.resize(M.a*M.b);
     fs.read((char*)M.A.data(),M.A.size());fs.read((char*)M.B.data(),M.B.size());
     assert(fs&&M.y+M.m*M.a<=m&&M.x+M.n*M.b<=n);
     items.emplace_back(std::move(M));
   }
 }
};
extern "C" Data* load(const char *f){return new Data(f);}
extern "C" void clean(Data *z){delete z;}
// arbitrary sorted vertex subsets
extern "C" void matrix(Data *z,int m,int n,const int* I,const int* J,s8* C){
 vector<int> u,w;
 for(const auto &v:z->items){
   int i=lower_bound(I,I+m,v.y)-I,i1=lower_bound(I+i,I+m,v.y+v.m*v.a)-I;
   if(i==i1)continue;
   int j=lower_bound(J,J+n,v.x)-J,j1=lower_bound(J+j,J+n,v.x+v.n*v.b)-J;
   if(j==j1)continue;
   u.resize(j1-j);w.resize(j1-j);
   for(int x=j;x<j1;x++){
       int q=J[x]-v.x;
       u[x-j]=q/v.b;w[x-j]=q%v.b;
   }
   for(int y=i;y<i1;y++){
      int d=I[y]-v.y;
      const s8 *L=v.A.data()+(d/v.a)*v.n,*R=v.B.data()+(d%v.a)*v.b;
      s8* dest=C+Int(y)*n+j;
      for(int t=0;t<j1-j;t++){
         int q=(dest[t]+L[u[t]]*R[w[t]])%p;
         dest[t]=q>125?q-p:q<-125?q+p:q;
      }
   }
 }
}
