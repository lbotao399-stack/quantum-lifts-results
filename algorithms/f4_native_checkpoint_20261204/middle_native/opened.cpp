// Literal native F4 trace opening. No colour projector or rank assumption.
#include <array>
#include <cstdint>
#include <cstring>
#include <memory>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace {
constexpr int D=26, DD=676, FULL=(1<<14)-1;
constexpr int height[4]={4,4,3,3}, offset[4]={0,4,8,11};
using Matrix=std::array<uint16_t,DD>;
struct Word { int parent=0, group=0; std::array<int,4> counts{}; };
struct Sequence { int word=0, rest=0; };
struct Division { int first, rest, sign; };
struct Entry { int row, col, value; };
std::string last_error;

class Context {
public:
 int p; size_t cache_limit, contractions=0, word_hits=0, word_misses=0;
 Matrix identity; std::array<Matrix,4> first, first_transpose;
 std::array<std::vector<Entry>,52> generators;
 std::vector<Word> words{{}}; std::vector<Sequence> sequences{{}};
 std::unordered_map<uint64_t,int> word_nodes, sequence_nodes;
 std::unordered_map<uint64_t,Matrix> values;
 std::unordered_map<uint64_t,int> trace_values;
 std::unordered_map<uint64_t,std::vector<Division>> divisions;

 Context(int prime,const uint16_t* xs,const int16_t* gs,size_t limit):p(prime),cache_limit(limit) {
  if(p!=1009 && p!=1013) throw std::runtime_error("unregistered prime");
  identity.fill(0);for(int i=0;i<D;i++)identity[i*D+i]=1;
  for(int q=0;q<4;q++)for(int i=0;i<D;i++)for(int j=0;j<D;j++) {
   int v=xs[q*DD+i*D+j];if(v<0||v>=p)throw std::runtime_error("first-jet residue out of range");
   first[q][i*D+j]=v;first_transpose[q][j*D+i]=v;
  }
  for(int a=0;a<52;a++)for(int i=0;i<D;i++)for(int j=0;j<D;j++) {
   int v=gs[a*DD+i*D+j];if(v)generators[a].push_back({i,j,v});
  }
 }
 int word_id(const int* groups,int count) {
  int id=0;
  for(int j=0;j<count;j++) {
   int group=groups[j];if(group<0||group>=4)throw std::runtime_error("Taylor group out of range");
   uint64_t key=uint64_t(id)*4+group;auto found=word_nodes.find(key);
   if(found!=word_nodes.end()){id=found->second;continue;}
   Word w;w.parent=id;w.group=group;w.counts=words[id].counts;w.counts[group]++;
   int target=words.size();words.push_back(w);word_nodes.emplace(key,target);id=target;
  }
  return id;
 }
 int sequence_id(const std::vector<int>& ids) {
  int rest=0;
  for(auto i=ids.rbegin();i!=ids.rend();++i) {
   uint64_t key=(uint64_t(*i)<<32)|uint32_t(rest);auto f=sequence_nodes.find(key);
   if(f!=sequence_nodes.end()){rest=f->second;continue;}
   int target=sequences.size();sequences.push_back({*i,rest});sequence_nodes.emplace(key,target);rest=target;
  }
  return rest;
 }
 const Matrix& word(int id,int mask) {
  if(!id){if(mask)throw std::runtime_error("unused Taylor labels");return identity;}
  uint64_t key=(uint64_t(id)<<14)|mask;auto found=values.find(key);
  if(found!=values.end()){word_hits++;return found->second;}
  word_misses++;Matrix answer{};const Word node=words[id];int g=node.group;
  int local=(mask>>offset[g])&((1<<height[g])-1);
  for(int label=0;label<height[g];label++)if(local&(1<<label)) {
   int previous=mask^(1<<(offset[g]+label));int remain=(previous>>offset[g])&((1<<height[g])-1);
   int negative=__builtin_popcount(unsigned(remain>>(label+1)))&1;
   const Matrix& left=word(node.parent,previous);const Matrix& right=first_transpose[label];
   for(int i=0;i<D;i++)for(int j=0;j<D;j++) {
    uint32_t sum=0;for(int k=0;k<D;k++)sum+=uint32_t(left[i*D+k])*right[j*D+k];
    int value=sum%p,at=i*D+j;
    answer[at]=(int(answer[at])+(negative?p-value:value))%p;
   }
  }
  return values.emplace(key,std::move(answer)).first->second;
 }
 void divide_rec(int g,int mask,const std::array<int,4>& counts,int chosen,int negative,std::vector<Division>& answer) {
  if(g==4){answer.push_back({chosen,mask^chosen,negative?-1:1});return;}
  int available=(mask>>offset[g])&((1<<height[g])-1);
  for(int selected=available;;selected=(selected-1)&available) {
   if(__builtin_popcount(unsigned(selected))==counts[g]) {
    int rest=available^selected,inv=negative;
    for(int a=0;a<height[g];a++)if(selected&(1<<a))inv^=(__builtin_popcount(unsigned(rest&((1<<a)-1)))&1);
    divide_rec(g+1,mask,counts,chosen|(selected<<offset[g]),inv,answer);
   }
   if(!selected)break;
  }
 }
 const std::vector<Division>& split(int mask,const std::array<int,4>& counts) {
  uint64_t packed=0;for(int g=0;g<4;g++){if(counts[g]<0||counts[g]>height[g])throw std::runtime_error("bad Taylor count");packed|=uint64_t(counts[g])<<(3*g);}
  uint64_t key=(packed<<14)|mask;auto f=divisions.find(key);if(f!=divisions.end())return f->second;
  std::vector<Division> result;divide_rec(0,mask,counts,0,0,result);
  return divisions.emplace(key,std::move(result)).first->second;
 }
 int traces(int seq,int mask) {
  if(!seq)return mask==0;
  uint64_t key=(uint64_t(seq)<<14)|mask;auto f=trace_values.find(key);if(f!=trace_values.end())return f->second;
  Sequence s=sequences[seq];int value=0;
  if(!s.rest){const Matrix& m=word(s.word,mask);for(int i=0;i<D;i++)value+=m[i*D+i];value%=p;}
  else {
   const auto parts=split(mask,words[s.word].counts);
   for(const auto& part:parts){const Matrix& m=word(s.word,part.first);int t=0;for(int i=0;i<D;i++)t+=m[i*D+i];
    int term=int(int64_t(t%p)*traces(s.rest,part.rest)%p);value=(value+(part.sign<0?p-term:term))%p;}
  }
  trace_values.emplace(key,value);return value;
 }
 int pair_index(int a,int b) {if(a>b)std::swap(a,b);int n=0;for(int i=0;i<4;i++)for(int j=i+1;j<4;j++,n++)if(a==i&&b==j)return n;throw std::runtime_error("invalid native pair");}
 void opening(int prefix,const int* open,int arity,int spectators,int global_phase,uint16_t* out,int mask=FULL) {
  if(arity!=1 && arity!=2)throw std::runtime_error("opening arity must be one or two");
  if(mask<0||mask>FULL||(global_phase!=1&&global_phase!=-1))throw std::runtime_error("invalid mask or Taylor sign");
  int count=arity==1?4:6;std::vector<Matrix> matrices(count);auto counts=words[prefix].counts;
  for(int j=0;j<arity;j++){if(open[j]<0||open[j]>=4)throw std::runtime_error("opened Taylor group out of range");counts[open[j]]++;}
  auto complete_counts=counts;for(int s=spectators;s;s=sequences[s].rest)for(int g=0;g<4;g++)complete_counts[g]+=words[sequences[s].word].counts[g];
  for(int g=0;g<4;g++)if(complete_counts[g]!=__builtin_popcount(unsigned((mask>>offset[g])&((1<<height[g])-1))))throw std::runtime_error("recipe and Taylor-mask counts differ");
  std::vector<Division> parts=spectators?split(mask,counts):std::vector<Division>{{mask,0,1}};
  for(const auto& part:parts) {
   int scalar=traces(spectators,part.rest);if(!scalar)continue;
   int g=open[0];for(int a=0;a<height[g];a++)if(part.first&(1<<(offset[g]+a))) {
    int start_b=arity==1?0:0, end_b=arity==1?1:height[open[1]];
    for(int b=start_b;b<end_b;b++) {
     if(arity==2&&(a==b||!(part.first&(1<<(offset[open[1]]+b)))))continue;
     int previous=part.first,negative=0;
     if(arity==2) {
      negative=(a>b);int h=open[1];previous^=1<<(offset[h]+b);
      int local=(previous>>offset[h])&((1<<height[h])-1);negative^=__builtin_popcount(unsigned(local>>(b+1)))&1;
     }
     previous^=1<<(offset[g]+a);int local=(previous>>offset[g])&((1<<height[g])-1);
     negative^=__builtin_popcount(unsigned(local>>(a+1)))&1;
     int index=arity==1?a:pair_index(a,b);const Matrix& m=word(prefix,previous);
     int sign=global_phase*part.sign*(negative?-1:1),factor=sign<0?p-scalar:scalar;
     for(int k=0;k<DD;k++)matrices[index][k]=(matrices[index][k]+uint32_t(factor)*m[k])%p;
    }
   }
  }
  for(int q=0;q<count;q++)for(int a=0;a<52;a++) {
   int64_t sum=0;for(const auto& e:generators[a])sum+=int64_t(e.value)*matrices[q][e.col*D+e.row];
   int value=sum%p;if(value<0)value+=p;out[q*52+a]=value;
  }
  contractions++;if(values.size()>cache_limit){values.clear();trace_values.clear();}
 }
};
}

extern "C" {
void* f4_open_create(int prime,const uint16_t* first,const int16_t* generators,size_t cache_limit) {
 try{return new Context(prime,first,generators,cache_limit);}catch(const std::exception& e){last_error=e.what();return nullptr;}
}
void f4_open_destroy(void* pointer){delete static_cast<Context*>(pointer);}
const char* f4_open_error(){return last_error.c_str();}
int f4_open_evaluate(void* pointer,const int* prefix,int prefix_length,const int* opened,int arity,
                     const int* spectator_groups,const int* spectator_lengths,int spectator_count,int phase,uint16_t* out) {
 try {
  auto& c=*static_cast<Context*>(pointer);int w=c.word_id(prefix,prefix_length);std::vector<int> ids;int at=0;
  for(int k=0;k<spectator_count;k++){ids.push_back(c.word_id(spectator_groups+at,spectator_lengths[k]));at+=spectator_lengths[k];}
  c.opening(w,opened,arity,c.sequence_id(ids),phase,out);return 0;
 }catch(const std::exception& e){last_error=e.what();return -1;}
}
int f4_open_scalar(void* pointer,const int* groups,const int* lengths,int count,int phase) {
 try{auto& c=*static_cast<Context*>(pointer);std::vector<int>ids;int at=0;for(int k=0;k<count;k++){ids.push_back(c.word_id(groups+at,lengths[k]));at+=lengths[k];}
  int value=c.traces(c.sequence_id(ids),FULL);if(c.values.size()>c.cache_limit){c.values.clear();c.trace_values.clear();}
  return phase<0?(c.p-value)%c.p:value;
 }catch(const std::exception& e){last_error=e.what();return -1;}
}
int f4_open_partial(void* pointer,const int* prefix,int prefix_length,const int* opened,int arity,int mask,int phase,uint16_t* out) {
 try{auto& c=*static_cast<Context*>(pointer);c.opening(c.word_id(prefix,prefix_length),opened,arity,0,phase,out,mask);return 0;}
 catch(const std::exception& e){last_error=e.what();return -1;}
}
void f4_open_stats(void* pointer,uint64_t* out){auto& c=*static_cast<Context*>(pointer);out[0]=c.contractions;out[1]=c.word_hits;out[2]=c.word_misses;out[3]=c.values.size();out[4]=c.words.size();out[5]=c.divisions.size();}
}
