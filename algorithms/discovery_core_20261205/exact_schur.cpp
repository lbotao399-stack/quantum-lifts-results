// Primitive integral sparse elimination.  Every row operation is over Q.
#include <algorithm>
#include <gmpxx.h>
#include <cstdint>
#include <fstream>
#include <functional>
#include <iostream>
#include <limits>
#include <queue>
#include <stdexcept>
#include <string>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <vector>
using U=std::uint64_t;
using Z=mpz_class;
using Q=mpq_class;
using Row=std::unordered_map<std::uint32_t,Z>;
template<class T>T read(std::istream&s){T x;s.read(reinterpret_cast<char*>(&x),sizeof x);if(!s)throw std::runtime_error("truncated input");return x;}
Z gcd(const Z&a,const Z&b){Z result;mpz_gcd(result.get_mpz_t(),a.get_mpz_t(),b.get_mpz_t());return result;}
Q ratio(const Z&a,const Z&b){Q result(a,b);result.canonicalize();return result;}
U bits(const Z&v){return v==0?0:mpz_sizeinbase(v.get_mpz_t(),2);}

int main(int argc,char**argv)try{
 if(argc!=4)throw std::runtime_error("usage: exact_schur input.bin output.json bit_limit");
 std::ifstream input(argv[1],std::ios::binary);
 U n=read<U>(input),m=read<U>(input),nnz=read<U>(input),limit=std::stoull(argv[3]);
 if(n>UINT32_MAX||m>UINT32_MAX)throw std::runtime_error("index overflow");
 std::vector<Row>rows(n);std::vector<Q>scale(n,Q(1));
 std::vector<std::unordered_set<std::uint32_t>>columns(m);std::vector<bool>active(n,true);
 using Item=std::pair<U,std::uint32_t>;
 std::priority_queue<Item,std::vector<Item>,std::greater<Item>>queue;
 U entries=0,maxbits=0;
 for(U r=0;r<n;++r){
  U k=read<U>(input);rows[r].reserve(k*2+1);Z divisor=0;
  for(U j=0;j<k;++j){auto c=read<std::uint32_t>(input);auto v=read<std::int64_t>(input);
   if(c>=m||!v||rows[r].count(c))throw std::runtime_error("invalid sparse entry");
   rows[r][c]=v;columns[c].insert(r);++entries;maxbits=std::max(maxbits,bits(rows[r][c]));divisor=gcd(divisor,Z(v));}
  if(k){for(auto&[c,v]:rows[r]){v/=divisor;maxbits=std::max(maxbits,bits(v));}scale[r]=ratio(Z(1),divisor);queue.emplace(k,r);}
 }
 if(entries!=nnz)throw std::runtime_error("nnz mismatch");
 U peak=entries,updates=0;bool completed=true;
 std::vector<std::pair<U,U>>pivots;Q determinant(1);
 while(!queue.empty()){
  auto[size,r]=queue.top();queue.pop();if(!active[r]||rows[r].size()!=size||size==0)continue;
  if(limit&&maxbits>limit){completed=false;break;}
  U degree=std::numeric_limits<U>::max();std::uint32_t c=0;
  for(auto&[col,value]:rows[r])if(columns[col].size()<degree||(columns[col].size()==degree&&col<c)){degree=columns[col].size();c=col;}
  Z pivot=rows[r].at(c);determinant*=Q(pivot)/scale[r];pivots.emplace_back(r,c);
  std::vector<std::uint32_t>affected(columns[c].begin(),columns[c].end());
  for(auto other:affected)if(other!=r){
   Z factor=rows[other].at(c);rows[other].erase(c);columns[c].erase(other);--entries;
   for(auto&[col,value]:rows[other]){value*=pivot;maxbits=std::max(maxbits,bits(value));++updates;}
   for(auto&[col,value]:rows[r])if(col!=c){
    auto found=rows[other].find(col);Z changed=-factor*value;maxbits=std::max(maxbits,bits(changed));
    if(found!=rows[other].end())changed+=found->second;
    maxbits=std::max(maxbits,bits(changed));
    if(changed!=0){if(found==rows[other].end()){rows[other].emplace(col,std::move(changed));columns[col].insert(other);++entries;peak=std::max(peak,entries);}else found->second=std::move(changed);}
    else if(found!=rows[other].end()){rows[other].erase(found);columns[col].erase(other);--entries;}
    ++updates;
   }
   if(!rows[other].empty()){
    Z divisor=0;for(auto&[col,value]:rows[other]){maxbits=std::max(maxbits,bits(value));if(divisor!=1)divisor=gcd(divisor,value);}
    if(divisor!=1)for(auto&[col,value]:rows[other])value/=divisor;
    scale[other]*=ratio(pivot,divisor);queue.emplace(rows[other].size(),other);
   }else scale[other]=Q(1);
  }
  for(auto&[col,value]:rows[r]){columns[col].erase(r);--entries;}
  Row().swap(rows[r]);scale[r]=Q(1);active[r]=false;
 }
 if(completed&&entries)throw std::runtime_error("nonzero residual after completion");
 if(determinant.get_den()!=1)throw std::runtime_error("original minor determinant is not integral");
 std::ofstream output(argv[2]);
 output<<"{\"completed\":"<<(completed?"true":"false")<<",\"rank_lower_bound\":"<<pivots.size()<<",\"exact_rank\":";
 if(completed)output<<pivots.size();else output<<"null";
 output<<",\"determinant\":\""<<determinant.get_num()<<"\",\"peak_sparse_entries\":"<<peak<<",\"integer_update_operations\":"<<updates<<",\"maximum_intermediate_coefficient_bits\":"<<maxbits<<",\"residual_sparse_entries\":"<<entries<<",\"rows\":[";
 for(U i=0;i<pivots.size();++i){if(i)output<<',';output<<pivots[i].first;}output<<"],\"columns\":[";
 for(U i=0;i<pivots.size();++i){if(i)output<<',';output<<pivots[i].second;}output<<"]}\n";
 return 0;
}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 2;}
