// Independent literal four-cubic scalar and forward directional derivative.
// No BLAS, floating point, reverse differentiation, or colour decomposition.
#include <array>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
std::string last_error;
struct DualTensor { std::vector<std::uint32_t> value, tangent; };
struct DualMatrix { std::vector<std::uint32_t> value, tangent; };
constexpr int orders[6][3]={{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
int parity(const int* a,int n) {
  int inversions=0;
  for(int i=0;i<n;++i) for(int j=i+1;j<n;++j) inversions+=(a[i]>a[j]);
  return inversions%2 ? -1 : 1;
}
struct Engine {
  int n; std::uint32_t p; std::size_t fourth;
  Engine(int size,std::uint32_t prime):n(size),p(prime),fourth(std::size_t(size)*size*size*size) {
    if(n<1 || n>26 || p<2 || p>1013) throw std::runtime_error("unsupported size or modulus");
    if(std::uint64_t(2*n)*(p-1)*(p-1)>UINT32_MAX) throw std::runtime_error("dual accumulation bound");
    if(2*std::uint64_t(fourth)*(p-1)*(p-1)>UINT64_MAX) throw std::runtime_error("scalar accumulation bound");
  }
  std::uint32_t reduce(std::int64_t a) const {a%=p;if(a<0)a+=p;return a;}
  DualTensor zero() const {return {std::vector<std::uint32_t>(fourth),std::vector<std::uint32_t>(fourth)};}
  void add(DualTensor& out,const DualTensor& a,int sign) const {
    for(std::size_t k=0;k<fourth;++k) {
      auto v=sign>0 ? out.value[k]+a.value[k] : out.value[k]+p-a.value[k];
      auto d=sign>0 ? out.tangent[k]+a.tangent[k] : out.tangent[k]+p-a.tangent[k];
      out.value[k]=v>=p?v-p:v;out.tangent[k]=d>=p?d-p:d;
    }
  }
  DualTensor apply(const DualMatrix& m,const DualTensor& a,int axis) const {
    std::size_t stride=1;for(int k=axis+1;k<4;++k)stride*=n;
    const auto blocks=fourth/(std::size_t(n)*stride);
    auto out=zero();
    for(std::size_t b=0;b<blocks;++b) for(int i=0;i<n;++i) {
      auto* ov=out.value.data()+(b*n+i)*stride;
      auto* od=out.tangent.data()+(b*n+i)*stride;
      for(int j=0;j<n;++j) {
        auto mv=m.value[i*n+j],md=m.tangent[i*n+j];
        if(!mv && !md)continue;
        const auto* av=a.value.data()+(b*n+j)*stride;
        const auto* ad=a.tangent.data()+(b*n+j)*stride;
        for(std::size_t k=0;k<stride;++k) {ov[k]+=mv*av[k];od[k]+=md*av[k]+mv*ad[k];}
      }
    }
    for(std::size_t k=0;k<fourth;++k) {out.value[k]%=p;out.tangent[k]%=p;}
    return out;
  }
  DualMatrix bracket(const DualMatrix& a,const DualMatrix& b) const {
    DualMatrix out{std::vector<std::uint32_t>(n*n),std::vector<std::uint32_t>(n*n)};
    for(int i=0;i<n;++i)for(int j=0;j<n;++j) {
      std::int64_t v=0,d=0;
      for(int k=0;k<n;++k) {
        v+=std::int64_t(a.value[i*n+k])*b.value[k*n+j]-std::int64_t(b.value[i*n+k])*a.value[k*n+j];
        d+=std::int64_t(a.tangent[i*n+k])*b.value[k*n+j]+std::int64_t(a.value[i*n+k])*b.tangent[k*n+j]
          -std::int64_t(b.tangent[i*n+k])*a.value[k*n+j]-std::int64_t(b.value[i*n+k])*a.tangent[k*n+j];
      }
      out.value[i*n+j]=reduce(v);out.tangent[i*n+j]=reduce(d);
    }
    return out;
  }
  DualMatrix transpose(const DualMatrix& a) const {
    DualMatrix out=a;
    for(int i=0;i<n;++i)for(int j=0;j<n;++j) {out.value[j*n+i]=a.value[i*n+j];out.tangent[j*n+i]=a.tangent[i*n+j];}
    return out;
  }
  DualTensor half(const std::array<DualMatrix,4>& x,const DualTensor& corner,const int* pattern,bool left) const {
    std::array<DualMatrix,4> operators=x;
    if(left)for(auto& a:operators)a=transpose(a);
    auto epsilon4=zero();
    for(int i=0;i<4;++i)for(int j=i+1;j<4;++j) {
      int rest[2],at=0;for(int r=0;r<4;++r)if(r!=i && r!=j)rest[at++]=r;
      auto c=bracket(x[i],x[j]);if(left)c=transpose(c);
      auto first=apply(c,corner,pattern[0]);
      for(int swap=0;swap<2;++swap) {
        int k=rest[swap],l=rest[1-swap],labels[4]={i,j,k,l};
        auto second=apply(operators[k],first,pattern[1]);
        auto third=apply(operators[l],second,pattern[2]);
        add(epsilon4,third,parity(labels,4));
      }
    }
    auto out=zero();
    for(const auto& order:orders) {
      auto a=apply(operators[order[0]],epsilon4,pattern[3]);
      auto b=apply(operators[order[1]],a,pattern[4]);
      auto c=apply(operators[order[2]],b,pattern[5]);
      add(out,c,parity(order,3));
    }
    return out;
  }
  void run(const std::uint32_t* lower,const std::uint32_t* upper,const std::uint32_t* xraw,
           const std::uint32_t* draw,const int* left,const int* right,const int* join,std::uint32_t* output) const {
    for(int j=0;j<6;++j)if(left[j]<0||left[j]>3||right[j]<0||right[j]>3)throw std::runtime_error("invalid tensor axis");
    bool used[4]={};for(int k=0;k<4;++k){if(join[k]<0||join[k]>3||used[join[k]])throw std::runtime_error("invalid join");used[join[k]]=true;}
    std::array<DualMatrix,4> x;
    for(int a=0;a<4;++a) {
      x[a].value.assign(xraw+a*n*n,xraw+(a+1)*n*n);x[a].tangent.assign(draw+a*n*n,draw+(a+1)*n*n);
      for(int j=0;j<n*n;++j)if(x[a].value[j]>=p||x[a].tangent[j]>=p)throw std::runtime_error("nonresidue matrix entry");
    }
    auto lo=zero(),hi=zero();
    for(std::size_t k=0;k<fourth;++k){if(lower[k]>=p||upper[k]>=p)throw std::runtime_error("nonresidue corner entry");lo.value[k]=lower[k];hi.value[k]=upper[k];}
    auto a=half(x,lo,left,true),b=half(x,hi,right,false);
    std::uint64_t value=0,tangent=0;
    for(std::size_t k=0;k<fourth;++k) {
      std::size_t t=k;int digits[4],permuted[4];
      for(int r=3;r>=0;--r){digits[r]=t%n;t/=n;}
      for(int r=0;r<4;++r)permuted[join[r]]=digits[r];
      std::size_t q=0;for(int r=0;r<4;++r)q=q*n+permuted[r];
      value+=std::uint64_t(a.value[k])*b.value[q];
      tangent+=std::uint64_t(a.tangent[k])*b.value[q]+std::uint64_t(a.value[k])*b.tangent[q];
    }
    output[0]=value%p;output[1]=tangent%p;
  }
};
}
extern "C" const char* f4_tensor_dual_error(){return last_error.c_str();}
extern "C" int f4_tensor_dual(int n,std::uint32_t p,const std::uint32_t* lo,const std::uint32_t* hi,
  const std::uint32_t* x,const std::uint32_t* dx,const int* left,const int* right,const int* join,std::uint32_t* out) {
  try{Engine(n,p).run(lo,hi,x,dx,left,right,join,out);return 0;}
  catch(const std::exception& e){last_error=e.what();return 1;}
}
