// Independent SO(N) Wick verifier.  No union-find is used here.
// Covariance choices produce a graph of degree at most two on row indices;
// its connected components are counted by bit-set graph traversal.
#include <algorithm>
#include <array>
#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

namespace {
constexpr int bound = 12;
std::unordered_map<std::string, int64_t> saved;

int64_t evaluate_graph(const std::array<int, bound>& a,
                       const std::array<int, bound>& b, int n, int size) {
  std::string key;
  key.push_back(n); key.push_back(size);
  for (int i=0;i<n;++i) key.push_back(a[i]);
  for (int i=0;i<n;++i) key.push_back(b[i]);
  auto existing=saved.find(key);
  if (existing!=saved.end()) return existing->second;
  int64_t answer=0;
  for (unsigned choice=0;choice<(1u<<n);++choice) {
    uint32_t neighbours[2*bound]={};
    auto edge=[&](int x,int y) {neighbours[x]|=1u<<y;neighbours[y]|=1u<<x;};
    for (int i=0;i<n;++i) {
      if (choice&(1u<<i)) {edge(i,n+b[i]);edge(a[i],n+i);}
      else {edge(i,n+i);edge(a[i],n+b[i]);}
    }
    uint32_t remaining=(1u<<(2*n))-1;
    int components=0;
    while (remaining) {
      ++components;
      uint32_t frontier=remaining&(~remaining+1);
      remaining^=frontier;
      while (frontier) {
        int vertex=__builtin_ctz(frontier);
        frontier&=frontier-1;
        uint32_t fresh=neighbours[vertex]&remaining;
        remaining^=fresh;frontier|=fresh;
      }
    }
    int64_t contribution=1;
    for (int j=0;j<components;++j) contribution*=size;
    if (__builtin_parity(choice)) answer-=contribution;
    else answer+=contribution;
  }
  saved.emplace(key,answer);
  return answer;
}

int64_t pairing(const int* left_letters,const int* left_successors,
                const int* left_map,const int* right_letters,
                const int* right_successors,const int* parity,int n,int size) {
  std::array<int,bound> a{},b{},matching{},inverse{};
  for(int i=0;i<n;++i) a[left_map[i]]=left_map[left_successors[i]];
  std::vector<std::vector<int>> source_groups,target_groups;
  for(int letter=0;letter<n;++letter) {
    std::vector<int> source,target;
    for(int i=0;i<n;++i) {
      if(left_letters[i]==letter) source.push_back(i);
      if(right_letters[i]==letter) target.push_back(i);
    }
    if(!source.empty()) {source_groups.push_back(source);target_groups.push_back(target);}
  }
  int64_t result=0;
  auto enumerate=[&](auto&& self,unsigned group)->void {
    if(group==source_groups.size()) {
      for(int i=0;i<n;++i) inverse[matching[i]]=i;
      for(int i=0;i<n;++i)
        b[left_map[i]]=left_map[inverse[right_successors[matching[i]]]];
      std::vector<int> odd_images;
      for(int i=0;i<n;++i) if(parity[left_letters[i]]) odd_images.push_back(matching[i]);
      int inversions=0;
      for(unsigned i=0;i<odd_images.size();++i)
        for(unsigned j=i+1;j<odd_images.size();++j)
          if(odd_images[i]>odd_images[j]) ++inversions;
      int64_t term=evaluate_graph(a,b,n,size);
      result+=(inversions%2)?-term:term;
      return;
    }
    auto positions=target_groups[group];
    do {
      for(unsigned i=0;i<positions.size();++i) matching[source_groups[group][i]]=positions[i];
      self(self,group+1);
    } while(std::next_permutation(positions.begin(),positions.end()));
  };
  enumerate(enumerate,0);
  return result;
}
}

extern "C" int wick_gram(int n,int size,int count,const int* letters,
                        const int* successors,const int* maps,
                        const int* parities,int64_t* out) {
  if(n<1||n>bound||size<2) return -1;
  for(int a=0;a<count;++a) for(int b=0;b<=a;++b) {
    int64_t value=pairing(letters+a*n,successors+a*n,maps+a*n,
                          letters+b*n,successors+b*n,parities,n,size);
    out[a*count+b]=out[b*count+a]=value;
  }
  return 0;
}
extern "C" uint64_t wick_cache_size() {return saved.size();}
extern "C" void wick_clear_cache() {saved.clear();}
