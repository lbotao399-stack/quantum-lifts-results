// Separate uint32/uint64 implementation of the full literal graph gradient.
// The epsilon-four and epsilon-three adjoints are written explicitly.
// No producer code, automatic tape, BLAS, floating point or colour projection.
#include <algorithm>
#include <array>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>
namespace {
using Vector=std::vector<std::uint32_t>;
std::string error_text;
constexpr int permutations[6][3]={{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
int sign(const int* a,int n){int s=0;for(int i=0;i<n;++i)for(int j=i+1;j<n;++j)s+=a[i]>a[j];return s%2?-1:1;}
struct Oracle {
  int n=26;std::uint32_t p;std::size_t fourth=26*26*26*26;
  using Matrices=std::array<Vector,10>;
  Oracle(std::uint32_t prime):p(prime){if(p!=1009&&p!=1013)throw std::runtime_error("unregistered prime");}
  std::uint32_t mod(std::int64_t x) const{x%=p;if(x<0)x+=p;return x;}
  Vector transpose(const Vector& a) const{Vector b(a.size());for(int i=0;i<n;++i)for(int j=0;j<n;++j)b[j*n+i]=a[i*n+j];return b;}
  void add(Vector& a,const Vector& b,int phase=1) const {
    for(std::size_t i=0;i<a.size();++i){auto x=phase>0?a[i]+b[i]:a[i]+p-b[i];a[i]=x>=p?x-p:x;}
  }
  Vector apply(const Vector& a,const Vector& matrix,int axis) const {
    std::size_t stride=1;for(int k=axis+1;k<4;++k)stride*=n;
    auto blocks=fourth/(n*stride);Vector b(fourth);
    for(std::size_t block=0;block<blocks;++block)for(int i=0;i<n;++i){
      auto* target=b.data()+(block*n+i)*stride;
      for(int j=0;j<n;++j){auto x=matrix[i*n+j];if(!x)continue;const auto* from=a.data()+(block*n+j)*stride;
        for(std::size_t k=0;k<stride;++k)target[k]+=x*from[k];}
    }
    for(auto& x:b)x%=p;return b;
  }
  // d<g, M_axis a>/dM_ij, summing the other three native indices.
  Vector matrix_derivative(const Vector& a,const Vector& g,int axis) const {
    std::size_t stride=1;for(int k=axis+1;k<4;++k)stride*=n;
    auto blocks=fourth/(n*stride);Vector out(n*n);
    for(int i=0;i<n;++i)for(int j=0;j<n;++j){std::uint64_t sum=0;
      for(std::size_t block=0;block<blocks;++block){
        const auto* x=g.data()+(block*n+i)*stride;const auto* y=a.data()+(block*n+j)*stride;
        for(std::size_t k=0;k<stride;++k)sum+=std::uint64_t(x[k])*y[k];}
      out[i*n+j]=sum%p;}
    return out;
  }
  Vector bracket(const Vector& a,const Vector& b) const {
    Vector out(n*n);for(int i=0;i<n;++i)for(int j=0;j<n;++j){std::int64_t sum=0;
      for(int k=0;k<n;++k)sum+=std::int64_t(a[i*n+k])*b[k*n+j]-std::int64_t(b[i*n+k])*a[k*n+j];
      out[i*n+j]=mod(sum);}return out;
  }
  Vector epsilon4(const Vector& corner,const Matrices& m,const int* axes) const {
    Vector total(fourth);int pair=0;
    for(int i=0;i<4;++i)for(int j=i+1;j<4;++j,++pair){
      int other[2],at=0;for(int r=0;r<4;++r)if(r!=i&&r!=j)other[at++]=r;
      auto a=apply(corner,m[4+pair],axes[0]);
      for(int swap=0;swap<2;++swap){int k=other[swap],l=other[1-swap],labels[4]={i,j,k,l};
        auto b=apply(a,m[k],axes[1]);auto c=apply(b,m[l],axes[2]);add(total,c,sign(labels,4));}
    }return total;
  }
  Vector epsilon3(const Vector& a,const Matrices& m,const int* axes) const {
    Vector out(fourth);for(const auto& order:permutations){
      auto b=apply(a,m[order[0]],axes[0]);auto c=apply(b,m[order[1]],axes[1]);
      auto d=apply(c,m[order[2]],axes[2]);add(out,d,sign(order,3));}return out;
  }
  Matrices half_derivative(const Vector& corner,const Vector& middle,const Matrices& m,const int* axes,const Vector& seed) const {
    Matrices dm;for(auto& a:dm)a.resize(n*n);
    Vector middle_seed(fourth);
    for(const auto& order:permutations){
      auto a=apply(middle,m[order[0]],axes[3]);auto b=apply(a,m[order[1]],axes[4]);
      Vector g=seed;if(sign(order,3)<0)for(auto& x:g)x=x?p-x:0;
      add(dm[order[2]],matrix_derivative(b,g,axes[5]));g=apply(g,transpose(m[order[2]]),axes[5]);
      add(dm[order[1]],matrix_derivative(a,g,axes[4]));g=apply(g,transpose(m[order[1]]),axes[4]);
      add(dm[order[0]],matrix_derivative(middle,g,axes[3]));g=apply(g,transpose(m[order[0]]),axes[3]);
      add(middle_seed,g);
    }
    int pair=0;
    for(int i=0;i<4;++i)for(int j=i+1;j<4;++j,++pair){
      int other[2],at=0;for(int r=0;r<4;++r)if(r!=i&&r!=j)other[at++]=r;
      auto a=apply(corner,m[4+pair],axes[0]);
      for(int swap=0;swap<2;++swap){int k=other[swap],l=other[1-swap],labels[4]={i,j,k,l};
        auto b=apply(a,m[k],axes[1]);Vector g=middle_seed;
        if(sign(labels,4)<0)for(auto& x:g)x=x?p-x:0;
        add(dm[l],matrix_derivative(b,g,axes[2]));g=apply(g,transpose(m[l]),axes[2]);
        add(dm[k],matrix_derivative(a,g,axes[1]));g=apply(g,transpose(m[k]),axes[1]);
        add(dm[4+pair],matrix_derivative(corner,g,axes[0]));
      }
    }return dm;
  }
  void run(const std::uint32_t* lower,const std::uint32_t* upper,const std::uint32_t* raw,
           const int* left,const int* right,const int* join,std::uint32_t* out) const {
    bool used[4]={};for(int r=0;r<4;++r){if(join[r]<0||join[r]>3||used[join[r]])throw std::runtime_error("invalid join");used[join[r]]=true;}
    for(int r=0;r<6;++r)if(left[r]<0||left[r]>3||right[r]<0||right[r]>3)throw std::runtime_error("invalid axis");
    Vector lo(lower,lower+fourth),hi(upper,upper+fourth);
    for(auto x:lo)if(x>=p)throw std::runtime_error("nonresidue lower corner");
    for(auto x:hi)if(x>=p)throw std::runtime_error("nonresidue upper corner");
    Matrices m,mt;
    for(int r=0;r<4;++r){m[r].assign(raw+r*n*n,raw+(r+1)*n*n);for(auto x:m[r])if(x>=p)throw std::runtime_error("nonresidue input");}
    int pair=0;for(int i=0;i<4;++i)for(int j=i+1;j<4;++j,++pair)m[4+pair]=bracket(m[i],m[j]);
    for(int r=0;r<10;++r)mt[r]=transpose(m[r]);
    auto ml=epsilon4(lo,mt,left),mr=epsilon4(hi,m,right);
    auto a=epsilon3(ml,mt,left+3),b=epsilon3(mr,m,right+3);
    Vector seed_left(fourth),seed_right(fourth);std::uint64_t scalar=0;
    for(std::size_t k=0;k<fourth;++k){std::size_t t=k;int digits[4],other[4];
      for(int r=3;r>=0;--r){digits[r]=t%n;t/=n;}for(int r=0;r<4;++r)other[join[r]]=digits[r];
      std::size_t q=0;for(int r=0;r<4;++r)q=q*n+other[r];
      seed_left[k]=b[q];seed_right[q]=a[k];scalar+=std::uint64_t(a[k])*b[q];}
    out[0]=scalar%p;
    auto dl=half_derivative(lo,ml,mt,left,seed_left),dr=half_derivative(hi,mr,m,right,seed_right);
    for(auto& g:dl)g=transpose(g);
    std::array<Vector,4> dx;for(int r=0;r<4;++r){dx[r]=dl[r];add(dx[r],dr[r]);}
    pair=0;
    for(int i=0;i<4;++i)for(int j=i+1;j<4;++j,++pair){auto g=dl[4+pair];add(g,dr[4+pair]);
      auto dxi=bracket(g,transpose(m[j]));auto dxj=bracket(transpose(m[i]),g);
      add(dx[i],dxi);add(dx[j],dxj);
      std::copy(dl[4+pair].begin(),dl[4+pair].end(),out+1+4*n*n+pair*n*n);
      std::copy(dr[4+pair].begin(),dr[4+pair].end(),out+1+10*n*n+pair*n*n);
    }
    for(int r=0;r<4;++r)std::copy(dx[r].begin(),dx[r].end(),out+1+r*n*n);
  }
};
}
extern "C" const char* f4_integer_reverse_right_error(){return error_text.c_str();}
extern "C" int f4_integer_reverse_right(std::uint32_t p,const std::uint32_t* lo,const std::uint32_t* hi,
  const std::uint32_t* x,const int* left,const int* right,const int* join,std::uint32_t* out){
  try{Oracle(p).run(lo,hi,x,left,right,join,out);return 0;}
  catch(const std::exception& e){error_text=e.what();return 1;}
}
