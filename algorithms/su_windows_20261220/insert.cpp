#include "../g2_d2_20261219/field.cpp"
extern "C" void writeblock(int a,int b,int c,int d,int m,int n,int k,const s8* A,const s8* B,const int* ix,s8* C){
 if(k==0||m==0)return;
 vector<int> u(m),v(m);for(int j=0;j<m;j++){u[j]=ix[j]/d;v[j]=ix[j]%d;}
 for(int i=0;i<a;i++)for(int l=0;l<c;l++){
   s8 *w=C+Int(i*c+l)*n;
   const s8 *r=A+i*b,*s=B+l*d;
   for(int j=0;j<m;j++){
      int q=(w[j]+r[u[j]]*s[v[j]]*k)%p;
      w[j]=q>125?q-p:q<-125?q+p:q;
   }
 }
}
