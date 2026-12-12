#pragma once
#ifdef __AVX512VNNI__
inline __m512i modvec(__m512i x){
 auto q=_mm512_cvtps_epi32(_mm512_mul_ps(_mm512_cvtepi32_ps(x),_mm512_set1_ps(1.0f/prime)));
 auto p=_mm512_set1_epi32(prime);
 x=_mm512_sub_epi32(x,_mm512_mullo_epi32(q,p));
 return _mm512_mask_add_epi32(x,_mm512_movepi32_mask(x),x,p);
}
inline __m512i centered(__m512i x){
 return _mm512_mask_sub_epi16(x,_mm512_cmpgt_epi16_mask(x,_mm512_set1_epi16(prime/2)),x,_mm512_set1_epi16(prime));
}
inline void madd(F*p,const F*q,F a,int n){
 int j=0;auto s=_mm512_set1_epi32(a);
 for(;j+16<=n;j+=16){
  auto x=_mm512_cvtepi16_epi32(_mm256_loadu_si256((__m256i*)(p+j)));
  auto y=_mm512_cvtepi16_epi32(_mm256_loadu_si256((__m256i*)(q+j)));
  _mm256_storeu_si256((__m256i*)(p+j),_mm512_cvtepi32_epi16(modvec(_mm512_add_epi32(x,_mm512_mullo_epi32(y,s)))));
 }
 for(;j<n;j++)p[j]=m(p[j]+a*q[j]);
}
const int MR=6,NR=48;
void gemm(F*c,int s,const F*a,int sa,const F*b,int sb,int h,int k,int w){
 assert(k<=2048);
 int kc=min(256,2*(int(2147370000LL/(prime/2)/(prime/2))/2));
 assert(kc>=2);
 vector<F>A((h+MR)*kc),B(256*kc);
 for(int l=0;l<k;l+=kc){
  int u=min(k-l,kc),v=(u+1)&~1;
  vector<int> rows;
  for(int i=0;i<h;i++){
   F*q=A.data()+rows.size()*v;int x=0;
   __m512i any=_mm512_setzero_si512();
   for(int j=0;j<u;j+=32){
    __mmask32 mask=u-j>=32?0xffffffffu:(unsigned(1)<<(u-j))-1;
    auto r=_mm512_maskz_loadu_epi16(mask,a+i*sa+l+j);any=_mm512_or_si512(any,r);
    _mm512_storeu_si512(q+j,centered(r));
   }
   if(_mm512_test_epi32_mask(any,any))rows.push_back(i);
  }
  if(rows.empty())continue;
  int hs=rows.size();
  while(rows.size()%MR)rows.push_back(-1);
  for(int j=0;j<w;j+=NR){
   int f=min(NR,w-j);
   __mmask16 mask[3];
   for(int b0=0;b0<3;b0++)mask[b0]=(1u<<clamp(f-16*b0,0,16))-1;
   __m512i cur=_mm512_setzero_si512();
   for(int t=0;t<v;t+=2)for(int y=0;y<3;y++)if(mask[y]){
    auto*base=b+(l+t)*sb+j+16*y;
    auto r=_mm256_maskz_loadu_epi16(mask[y],base);
    auto q=t+1<u?_mm256_maskz_loadu_epi16(mask[y],base+sb):_mm256_setzero_si256();
    auto z=_mm512_or_si512(_mm512_cvtepu16_epi32(r),_mm512_slli_epi32(_mm512_cvtepu16_epi32(q),16));
    cur=_mm512_or_si512(cur,z);_mm512_storeu_si512(B.data()+t*NR+32*y,centered(z));
   }
   if(!_mm512_test_epi32_mask(cur,cur))continue;
   for(int i=0;i<hs;i+=MR){
    __m512i block[MR][3]={};
    for(int t=0;t<v;t+=2){
     __m512i pack[3];for(int y=0;y<3;y++)pack[y]=_mm512_loadu_si512(B.data()+t*NR+32*y);
     for(int x=0;x<MR;x++){
      int tmp;memcpy(&tmp,A.data()+(i+x)*v+t,4);
      auto r=_mm512_set1_epi32(tmp);
      for(int y=0;y<3;y++)block[x][y]=_mm512_dpwssd_epi32(block[x][y],r,pack[y]);
     }
    }
    for(int x=0;x<MR&&i+x<hs;x++)for(int y=0;y<3;y++)if(mask[y]){
     auto*base=c+rows[i+x]*s+j+16*y;
     auto r=_mm512_cvtepu16_epi32(_mm256_maskz_loadu_epi16(mask[y],base));
     _mm256_mask_storeu_epi16(base,mask[y],_mm512_cvtepi32_epi16(modvec(_mm512_add_epi32(block[x][y],r))));
    }
   }
  }
 }
}
#else
inline void madd(F*p,const F*q,F a,int n){for(int j=0;j<n;j++)p[j]=m(p[j]+a*q[j]);}
void gemm(F*c,int s,const F*a,int sa,const F*b,int sb,int h,int k,int w){
 for(int i=0;i<h;i++)for(int j=0;j<k;j++)if(int z=a[i*sa+j])madd(c+i*s,b+j*sb,z,w);
}
#endif
Mat product(const Mat&a,const Mat&b){
 assert(a.c==b.r);if(min({a.r,b.c,a.c})<22)return slow_prod(a,b);
 Mat r(a.r,b.c);
 for(int l=0;l<a.c;l+=512)gemm(r.row(0),r.c,a.row(0)+l,a.c,b.row(l),b.c,a.r,min(a.c-l,512),b.c);
 return r;
}
Mat operator*(const Mat&a,const Mat&b){return product(a,b);}
struct Receipt{
 vector<int>rows,cols;
 F det=1;
};
int panel_size=128;
Receipt rref(Mat&a,bool full=true){
 Receipt cert;
 vector<int>order(a.r);iota(order.begin(),order.end(),0);
 int n=0;
 for(int l=0;l<a.c&&n<a.r;l+=panel_size){
  int w=min(a.c-l,panel_size),z=0;
  Mat R(w,w),U(w,w);
  vector<F> b(w),s(w);
  vector<int> p;
  for(int i=n;i<a.r&&z<w;i++){
   copy_n(a.row(i)+l,w,b.begin());fill(s.begin(),s.end(),0);s[z]=1;
   for(int j=0;j<z;j++)if(F t=b[p[j]]){
    madd(b.data(),R.row(j),prime-t,w);madd(s.data(),U.row(j),prime-t,w);
   }
   int k=find_if(b.begin(),b.end(),[](F t){return t;})-b.begin();
   if(k==w)continue;
   p.push_back(k);cert.cols.push_back(l+k);cert.rows.push_back(order[i]);
   cert.det=mul(cert.det,b[k]);
   int f=inv(b[k]);
   madd(R.row(z),b.data(),f,w);madd(U.row(z),s.data(),f,w);
   for(int j=0;j<z;j++)if(F t=R(j,k)){
    madd(R.row(j),R.row(z),prime-t,w);madd(U.row(j),U.row(z),prime-t,w);
   }
   if(i!=n+z){
    swap(order[i],order[n+z]);
    swap_ranges(a.row(i)+l,a.row(i)+a.c,a.row(n+z)+l);
   }
   z++;
  }
  if(!z)continue;
  Mat C(a.r,z);
  for(int i=full?0:n+z;i<a.r;i++)if(i<n||i>=n+z)
   for(int j=0;j<z;j++)if(F v=a(i,l+p[j]))C(i,j)=prime-v;
  for(int j=l;j<a.c;j+=384){
   int d=min(a.c-j,384);
   Mat V(z,d);
   gemm(V.row(0),d,U.row(0),w,a.row(n)+j,a.c,z,z,d);
   for(int i=0;i<z;i++)copy_n(V.row(i),d,a.row(n+i)+j);
   int t=full?0:n+z;
   if(t<a.r)gemm(a.row(t)+j,a.c,C.row(t),z,V.row(0),d,a.r-t,z,d);
  }
  n+=z;
 }
 return cert;
}
vector<int>ech(Mat&a){
 if(a.c<32)return slow_ech(a);
 auto c=rref(a);
 auto p=c.cols;
 sort(p.begin(),p.end());
 Mat v(p.size(),a.c);
 for(int i=0;i<(int)p.size();i++)copy_n(a.row(i),a.c,v.row(lower_bound(p.begin(),p.end(),c.cols[i])-p.begin()));
 copy(v.v.begin(),v.v.end(),a.v.begin());
 return p;
}