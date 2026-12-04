// Exact sparse Schur elimination over F_p.  No native scientific conventions live here.
#include <algorithm>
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

using U = std::uint64_t;
using Row = std::unordered_map<std::uint32_t, std::uint32_t>;
template<class T> T read(std::istream& s) { T x; s.read(reinterpret_cast<char*>(&x),sizeof x); if(!s) throw std::runtime_error("truncated input"); return x; }
template<class T> void write(std::ostream& s,T x) { s.write(reinterpret_cast<const char*>(&x),sizeof x); if(!s) throw std::runtime_error("output failure"); }
U power(U a,U k,U p) { U b=1; for(;k;k>>=1,a=a*a%p) if(k&1)b=b*a%p; return b; }

int main(int argc,char**argv) try {
    if(argc!=4)throw std::runtime_error("usage: sparse_schur input.bin output.bin max_update_work");
    std::ifstream input(argv[1],std::ios::binary);
    U n=read<U>(input),m=read<U>(input),nnz=read<U>(input),p=read<U>(input);
    const U work_limit=std::stoull(argv[3]);
    if(n>UINT32_MAX||m>UINT32_MAX||p<2||p>INT32_MAX)throw std::runtime_error("unsupported dimensions/modulus");
    std::vector<Row> rows(n);
    std::vector<std::unordered_set<std::uint32_t>> columns(m);
    std::vector<bool> active(n,true);
    using Item=std::pair<U,std::uint32_t>;
    std::priority_queue<Item,std::vector<Item>,std::greater<Item>> queue;
    U entries=0;
    for(U r=0;r<n;++r) {
        U k=read<U>(input); rows[r].reserve(k*2+1);
        for(U j=0;j<k;++j) {
            auto c=read<std::uint32_t>(input),v=read<std::uint32_t>(input);
            if(c>=m||!v||v>=p||rows[r].count(c))throw std::runtime_error("invalid sparse entry");
            rows[r][c]=v;columns[c].insert(r);++entries;
        }
        if(k)queue.emplace(k,r);
    }
    if(entries!=nnz)throw std::runtime_error("nnz mismatch");
    U peak=entries,updates=0;
    std::vector<std::tuple<U,U,U>> pivots;
    while(!queue.empty()) {
        auto [size,r]=queue.top();queue.pop();
        if(!active[r]||rows[r].size()!=size||size==0)continue;
        // Choose a sparsest row, then its sparsest column.  Ties use native ids.
        U degree=std::numeric_limits<U>::max();std::uint32_t c=0;
        for(auto [col,value]:rows[r])
            if(columns[col].size()<degree||(columns[col].size()==degree&&col<c))
                degree=columns[col].size(),c=col;
        U next=(size-1)*(degree-1);
        if(work_limit && updates+next>work_limit)break;
        U pivot=rows[r].at(c),inverse=power(pivot,p-2,p);
        pivots.emplace_back(r,c,pivot);
        std::vector<std::uint32_t> affected(columns[c].begin(),columns[c].end());
        for(auto other:affected)if(other!=r) {
            U factor=rows[other].at(c)*inverse%p;
            rows[other].erase(c);columns[c].erase(other);--entries;
            for(auto [col,value]:rows[r])if(col!=c) {
                auto found=rows[other].find(col);
                U old=found==rows[other].end()?0:found->second;
                U changed=(old+p-factor*value%p)%p;
                if(changed) {
                    if(found==rows[other].end()) { rows[other].emplace(col,changed);columns[col].insert(other);++entries;peak=std::max(peak,entries); }
                    else found->second=changed;
                } else if(found!=rows[other].end()) {
                    rows[other].erase(found);columns[col].erase(other);--entries;
                }
            }
            if(!rows[other].empty())queue.emplace(rows[other].size(),other);
        }
        for(auto [col,value]:rows[r]) {columns[col].erase(r);--entries;}
        Row().swap(rows[r]);active[r]=false;updates+=next;peak=std::max(peak,entries);
    }
    U live_rows=0;
    for(U r=0;r<n;++r)if(active[r]&&!rows[r].empty())++live_rows;
    std::ofstream output(argv[2],std::ios::binary);
    for(U x:{U(pivots.size()),live_rows,entries,peak,updates})write(output,x);
    for(auto [r,c,v]:pivots) {write(output,r);write(output,c);write(output,v);}
    for(U r=0;r<n;++r)if(active[r]&&!rows[r].empty()) {
        write(output,r);write(output,U(rows[r].size()));
        std::vector<std::pair<std::uint32_t,std::uint32_t>> sorted(rows[r].begin(),rows[r].end());
        std::sort(sorted.begin(),sorted.end());
        for(auto [c,v]:sorted) {write(output,c);write(output,v);}
    }
    return 0;
} catch(const std::exception&e) {std::cerr<<e.what()<<'\n';return 2;}
