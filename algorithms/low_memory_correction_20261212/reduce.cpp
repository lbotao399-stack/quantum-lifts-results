#include<algorithm>
#include<vector>
#include<cstdio>
#include<cstdint>
#include<cmath>
#include<cstring>
#include<cassert>
#include<string>
#include<ctime>
#include<dlfcn.h>
#include<sys/resource.h>
using namespace std;
constexpr int p=1000033,z=77639;
using multiply_t=void(*)(int,int,int,long,long,long,double,const double*,long,const double*,long,double,double*,long);
multiply_t gemm;
static int residue(int64_t x){x%=p;return int(x<0?x+p:x);}
static double bal(double x){return x-nearbyint(x*(1.0/p))*p;}
static int inv(int x){int64_t y=1;for(int a=p-2;a;a>>=1){if(a&1)y=residue(y*x);x=residue(int64_t(x)*x);}return int(y);}
static inline int get(FILE*f){int a;assert(fread(&a,4,1,f)==1);return a;}
static vector<int> vec(FILE*f,int n){vector<int>a(n);assert((int)fread(a.data(),4,n,f)==n);return a;}
static long long ops=0;
static void mm(int m,int n,int k,const double*a,int sa,const double*b,int sb,double*c,int sc,double alpha=1.,double beta=0.){
 assert(k<=4000&&m>0&&k>0&&n>0);
 gemm(101,111,111,m,n,k,alpha,a,sa,b,sb,beta,c,sc);ops+=(long long)m*n*k;
 for(int i=0;i<m;i++)for(int j=0;j<n;j++)c[(size_t)i*sc+j]=bal(c[(size_t)i*sc+j]);
}
static int inverse(double* x,int n,int l){
 if(n==0)return 1;
 if(n<=48){
  double a[48][96]={};int det=1;
  for(int i=0;i<n;i++){copy_n(x+i*l,n,a[i]);a[i][n+i]=1;}
  for(int j=0;j<n;j++){
   if(!a[j][j]){
    int h=j+1;while(h<n&&!a[h][j])h++;assert(h<n);
    swap_ranges(a[j]+j,a[j]+2*n,a[h]+j);det=p-det;
   }
   int v=(int)a[j][j];det=residue((int64_t)det*v);
   double c=bal(inv(v));
   for(int k=j;k<2*n;k++)a[j][k]=bal(a[j][k]*c);
   for(int i=0;i<n;i++)if(i!=j){
    c=a[i][j];
    for(int k=j;k<2*n;k++)a[i][k]=bal(a[i][k]-c*a[j][k]);
   }
  }
  for(int i=0;i<n;i++)copy_n(a[i]+n,n,x+i*l);return det;
 }
 int a=(n+1)/2,b=n-a;
 double *B=x+a,*C=x+a*l,*D=C+a;
 auto d=inverse(x,a,l);
 vector<double> y(a*b),w(a*b);
 mm(a,b,a,x,l,B,l,y.data(),b);
 mm(b,b,a,C,l,y.data(),b,D,l,-1,1);
 auto e=inverse(D,b,l);
 mm(b,a,a,C,l,x,l,w.data(),a);
 mm(a,b,b,y.data(),b,D,l,B,l,-1);
 mm(a,a,b,B,l,w.data(),a,x,l,-1,1);
 mm(b,a,b,D,l,w.data(),a,C,l,-1);
 return residue((long long)d*e);
}
struct Stage{vector<int> piv,cols;string base;};
static string tag(int j){return "work/step-"+to_string(j);}
static Stage previous(int j){
 auto path=tag(j);FILE*f=fopen((path+".idx").c_str(),"rb");assert(f);
 auto piv=vec(f,get(f)),cols=vec(f,get(f));fclose(f);return {piv,cols,path};
}
static bool living(int* a,int n){
 int c=0;for(int i=0;i<n;i++)c|=a[i];return c;
}
static void reduce(int b,int* mat,const Stage& old){
 int r=old.piv.size();vector<int> live;
 for(int i=0;i<r;i++)if(living(mat+(size_t)b*old.piv[i],b))live.push_back(i);
 if(live.empty())return;
 int k=live.size();
 vector<double> src(k*b);
 for(int i=0;i<k;i++){
  int *u=mat+(size_t)b*old.piv[live[i]];
  for(int j=0;j<b;j++){src[i*b+j]=u[j];u[j]=0;}
 }
 auto f=fopen((old.base+".chart").c_str(),"rb");assert(f);
 constexpr int strip=640;
 vector<int> input(strip*r);
 vector<double> chunk(strip*k),dest(strip*b);
 vector<int> used;
 for(int left=0;left<int(old.cols.size());left+=strip) {
  int h=min<int>(strip,old.cols.size()-left);
  assert((int)fread(input.data(),4,r*h,f)==r*h);used.clear();
  for(int i=0;i<h;i++) {
   int index=old.cols[left+i];
   if(binary_search(old.piv.begin(),old.piv.end(),index))continue;
   int any=0;
   double* out=chunk.data()+used.size()*k;
   int* here=input.data()+i*r;
   for(int j=0;j<k;j++){int val=here[live[j]];any|=val;out[j]=val;}
   if(any)used.push_back(index);
  }
  if(used.empty())continue;
  mm(used.size(),b,k,chunk.data(),k,src.data(),b,dest.data(),b);
  for(int i=0;i<(int)used.size();i++){
    int *row=mat+(size_t)used[i]*b;
    for(int j=0;j<b;j++){int val=row[j]-(int)dest[i*b+j];row[j]=val+(val<-(p/2))*p-(val>p/2)*p;}
  }
 }
 fclose(f);
}
static vector<int> firstPanel(string path,int r,int start,int b,const vector<int>& ids,const vector<Stage>& olds,int end){
 vector<int> matrix((z+1)*b,0);
 FILE* f=fopen((path+".values").c_str(),"rb");assert(f);
 vector<int> row(r);
 for(int id:ids){
  assert((int)fread(row.data(),4,r,f)==r);
  for(int j=0;j<b;j++){int v=row[start+j];matrix[(size_t)id*b+j]=v-p*(v>p/2);}
 }
 fclose(f);
 for(const auto& old:olds)reduce(b,matrix.data(),old);
 vector<int> cols;
 FILE* w=fopen(("work/strip"+to_string(start)).c_str(),"wb");assert(w);
 for(int j=0;j<end;j++)if(living(matrix.data()+(size_t)j*b,b)){
  cols.push_back(j);assert((int)fwrite(matrix.data()+(size_t)j*b,4,b,w)==b);
 }
 cols.push_back(z);assert((int)fwrite(matrix.data()+(size_t)z*b,4,b,w)==b);assert(!fclose(w));
 return cols;
}
static void save(FILE* f,const vector<int>& q){
 int n=q.size();assert(fwrite(&n,4,1,f)==1);assert((int)fwrite(q.data(),4,n,f)==n);
}
static int solve(int stage,string path,int end,const vector<int>& piv,const vector<int>& ids){
 int r=piv.size();
 vector<Stage> olds;for(int j=0;j<stage;j++)olds.push_back(previous(j));
 vector<vector<int>> strips;vector<int> used(z+1);
 struct Slice{int start,b;FILE*f;};
 vector<Slice>slices;int step=1430;
 for(int i=0;i<r;i+=step){
  int b=min(r-i,step);
  strips.push_back(firstPanel(path,r,i,b,ids,olds,end));
  for(int c:strips.back())used[c]=1;
  slices.push_back({i,b,nullptr});
 }
 used[z]=1;
 vector<int> cols;for(int i=0;i<=z;i++)if(used[i])cols.push_back(i);
 printf("step %d raw %zu r=%d active %zu ops %lld\n",stage,ids.size(),r,cols.size(),ops);fflush(stdout);
 auto base=tag(stage);FILE*f=fopen((base+".idx").c_str(),"wb");assert(f);save(f,piv);save(f,cols);assert(!fclose(f));
 FILE*w=fopen((base+".chart").c_str(),"wb");assert(w);
 if(!r){fclose(w);return 1;}
 vector<double> a(r*r);vector<int> v(r);
 for(int h=0;h<(int)slices.size();h++){
  auto& s=slices[h];s.f=fopen(("work/strip"+to_string(s.start)).c_str(),"rb");assert(s.f);
  auto& list=strips[h];for(int i=0;i<r;i++){
   auto pos=lower_bound(list.begin(),list.end(),piv[i])-list.begin();
   if(pos==(int)list.size()||list[pos]!=piv[i])continue;
   assert(!fseek(s.f,(long)pos*s.b*4,SEEK_SET));assert((int)fread(v.data(),4,s.b,s.f)==s.b);
   for(int j=0;j<s.b;j++)a[i*r+s.start+j]=v[j];
  }
  rewind(s.f);
 }
 auto determinant=inverse(a.data(),r,r);assert(determinant);
 constexpr int B=768;vector<double> x(B*r),y(B*r);vector<int> vec(B*r);vector<int> pos(slices.size());
 for(int i=0;i<(int)cols.size();i+=B){
  int n=min<int>(B,cols.size()-i);
  fill(x.begin(),x.begin()+n*r,0.);
  for(int h=0;h<(int)slices.size();h++){
   auto& s=slices[h];auto& list=strips[h];
   for(int j=0;j<n;j++)if(pos[h]<(int)list.size()&&list[pos[h]]==cols[i+j]){
    assert((int)fread(v.data(),4,s.b,s.f)==s.b);
    for(int l=0;l<s.b;l++)x[j*r+s.start+l]=v[l];
    pos[h]++;
   }
  }
  mm(n,r,r,x.data(),r,a.data(),r,y.data(),r);
  for(int j=0;j<n*r;j++)vec[j]=(int)y[j];
  for(int j=0;j<n;j++){
   int c=cols[i+j];auto pos=lower_bound(piv.begin(),piv.end(),c)-piv.begin();
   if(pos<r&&piv[pos]==c)for(int l=0;l<r;l++)assert(vec[j*r+l]==int(l==pos));
  }
  assert((int)fwrite(vec.data(),4,n*r,w)==n*r);
 }
 assert(!fclose(w));for(auto& s:slices){fclose(s.f);remove(("work/strip"+to_string(s.start)).c_str());}
 return determinant;
}
int main(int argc,char**argv){
 assert(argc==5);
 void* handle=dlopen(argv[1],RTLD_LOCAL|RTLD_NOW);
 if(!handle){fprintf(stderr,"%s\n",dlerror());return 3;}
 gemm=(multiply_t)dlsym(handle,"scipy_cblas_dgemm64_");assert(gemm);
 int stage=atoi(argv[2]);string path=argv[3];FILE* f=fopen(argv[4],"rb");assert(f);int end=get(f);auto piv=vec(f,get(f));auto ids=vec(f,get(f));fclose(f);
 assert(is_sorted(piv.begin(),piv.end()));
 auto d=solve(stage,path,end,piv,ids);
 rusage u{};getrusage(RUSAGE_SELF,&u);
 printf("determinant %d multiply-adds %lld rss %ld cpu %.6f\n",d,ops,u.ru_maxrss,double(clock())/CLOCKS_PER_SEC);
}
