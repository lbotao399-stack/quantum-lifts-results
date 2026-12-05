#include <array>
#include <cstdint>
#include <memory>
#include <stdexcept>
#include <unordered_map>
#include <vector>

// Only first-jet words occur here. All fourteen labelled epsilon slots,
// every point and every full26 matrix entry are retained.
struct Context {
  int points, prime;
  uint64_t max_entries, calls=0, misses=0, resets=0;
  std::vector<uint16_t> first_transpose;
  std::unordered_map<uint64_t, std::unique_ptr<uint16_t[]>> cache;
  static constexpr int offsets[4]={0,4,8,11};
  static constexpr int heights[4]={4,4,3,3};
  Context(int n, int p, const uint16_t *first, uint64_t cap):
    points(n), prime(p), max_entries(cap), first_transpose(n*4*26*26) {
    if ((p!=1009 && p!=1013) || n<1 || cap<1000) throw std::runtime_error("bad input");
    for(int a=0;a<n;++a) for(int k=0;k<4;++k)
      for(int i=0;i<26;++i) for(int j=0;j<26;++j)
        first_transpose[((a*4+k)*26+j)*26+i]=first[((a*4+k)*26+i)*26+j];
  }
  template<int P> const uint16_t *word(uint32_t sequence, int length, uint16_t mask) {
    ++calls;
    uint64_t key=((uint64_t(1)<<(2*length)) | sequence)<<14 | mask;
    auto found=cache.find(key);
    if(found!=cache.end()) return found->second.get();
    ++misses;
    auto result=std::make_unique<uint16_t[]>(points*26*26);
    if(!length) {
      if(mask) throw std::runtime_error("unused epsilon slots");
      for(int a=0;a<points;++a) for(int i=0;i<26;++i) result[a*676+i*26+i]=1;
    } else {
      int group=(sequence>>(2*(length-1)))&3;
      unsigned available=(mask>>offsets[group])&((1<<heights[group])-1);
      std::array<const uint16_t*,4> earlier{};
      std::array<int,4> labels{}, signs{};
      int count=0;
      for(int label=0;label<heights[group];++label) if(available&(1<<label)) {
        unsigned previous=mask^(1<<(offsets[group]+label));
        int sign=(__builtin_popcount(available>>(label+1))&1)?-1:1;
        earlier[count]=word<P>(sequence & ((uint32_t(1)<<(2*(length-1)))-1),length-1,previous);
        labels[count]=label; signs[count]=sign; ++count;
      }
      // At most four signed dot products, each with 26 factors in [0,P-1].
      // 4*26*(1013-1)^2=106512704 < 2^31, so signed int32 is exact.
      for(int a=0;a<points;++a) for(int i=0;i<26;++i) for(int j=0;j<26;++j) {
        int32_t total=0;
        for(int choice=0;choice<count;++choice) {
          const uint16_t *left=earlier[choice]+a*676+i*26;
          const uint16_t *right=first_transpose.data()+((a*4+labels[choice])*26+j)*26;
          int32_t dot=0;
          for(int k=0;k<26;++k) dot+=int32_t(left[k])*int32_t(right[k]);
          total+=signs[choice]*dot;
        }
        int value=total%P;
        result[a*676+i*26+j]=value<0?value+P:value;
      }
    }
    auto p=result.get(); cache.emplace(key,std::move(result)); return p;
  }
  const uint16_t *run(uint32_t sequence,int length,uint16_t mask) {
    // Clear only between complete top-level calls: recursive references
    // never outlive their allocation. The Python adapter copies each result.
    if(cache.size()>max_entries) {cache.clear(); ++resets;}
    return prime==1009 ? word<1009>(sequence,length,mask) : word<1013>(sequence,length,mask);
  }
};

extern "C" {
void *f4_words_new(int points,int prime,const uint16_t *first,uint64_t capacity) {
  try{return new Context(points,prime,first,capacity);}catch(...){return nullptr;}
}
const uint16_t *f4_words_eval(void *p,uint32_t sequence,int length,uint16_t mask) {
  try{return static_cast<Context*>(p)->run(sequence,length,mask);}catch(...){return nullptr;}
}
void f4_words_stats(void *p,uint64_t *output) {
  auto &c=*static_cast<Context*>(p);
  output[0]=c.calls;output[1]=c.misses;output[2]=c.cache.size();output[3]=c.resets;
}
void f4_words_free(void *p){delete static_cast<Context*>(p);}
int f4_rref_1009(uint16_t *matrix,int rows,int columns,int *pivots,int *origins) {
  for(int i=0;i<rows;++i) origins[i]=i;
  int rank=0;
  for(int column=0;column<columns && rank<rows;++column) {
    int selected=rank;
    while(selected<rows && !matrix[selected*columns+column]) ++selected;
    if(selected==rows) continue;
    if(selected!=rank) {
      for(int j=0;j<columns;++j) std::swap(matrix[selected*columns+j],matrix[rank*columns+j]);
      std::swap(origins[selected],origins[rank]);
    }
    int x=matrix[rank*columns+column], exponent=1007, inverse=1;
    while(exponent) {if(exponent&1) inverse=inverse*x%1009; x=x*x%1009; exponent>>=1;}
    for(int j=column;j<columns;++j) matrix[rank*columns+j]=int(matrix[rank*columns+j])*inverse%1009;
    for(int i=0;i<rows;++i) if(i!=rank) {
      int factor=matrix[i*columns+column];
      if(!factor) continue;
      for(int j=column;j<columns;++j) {
        int value=(int(matrix[i*columns+j])-factor*int(matrix[rank*columns+j]))%1009;
        matrix[i*columns+j]=value<0?value+1009:value;
      }
    }
    pivots[rank++]=column;
  }
  return rank;
}
}
