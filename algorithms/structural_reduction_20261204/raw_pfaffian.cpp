// Structural-family extension of the public ORIGINAL ordered trace-log transfer.
// Additional commuting bulk-path degree; no cyclic-tiling reduction.
// This retains the number of tiles and all ordinary presentations; it is
// independent of the candidate's marked cyclic-tiling reduction.
#include <algorithm>
#include <cstdint>
#include <exception>
#include <limits>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace {
using I = std::int64_t;
using U = std::uint64_t;
using Polynomial = std::unordered_map<U, I>;
struct Entry { int matrix; U mask, weight, used, bulk; I coefficient; };
struct Row { U mask, weight, used, bulk, count; I coefficient; };
struct MatrixEntry { int left, right, coefficient; };
const std::vector<std::vector<MatrixEntry>> matrices = {
    {{0,0,1},{1,1,-1}}, {{0,1,1}}, {{1,0,1}}, {{0,0,1},{1,1,1}}
};
struct Context {
    std::unordered_set<U> divisors;
    std::unordered_map<std::string,std::vector<Entry>> catalog;
    unsigned maximum = 0;
    U maximum_bulk = 0;
    std::vector<Row> result;
};
std::string error;

I checked(__int128 value) {
    if (value < std::numeric_limits<I>::min() || value > std::numeric_limits<I>::max())
        throw std::overflow_error("Exact raw Pfaffian integer overflow; no result accepted");
    return static_cast<I>(value);
}
void add(Polynomial& polynomial, U key, __int128 value) {
    auto found = polynomial.find(key);
    if (found == polynomial.end()) {
        I c = checked(value);
        if (c) polynomial.emplace(key,c);
    } else {
        found->second = checked(static_cast<__int128>(found->second) + value);
    }
}
int exterior(U left, U right) {
    unsigned exponent = 0;
    while (right) {
        unsigned j = __builtin_ctzll(right);
        right &= right-1;
        exponent += __builtin_popcountll(left >> (j+1));
    }
    return exponent%2 ? -1 : 1;
}
// State: weight(27 bits), mask(8), used(2), bulk(5), count(5), start(1), end(1).
U state(unsigned start,unsigned end,U mask,U weight,U used,U bulk,U count) {
    return (weight<<22)|(mask<<14)|(used<<12)|(bulk<<7)|(count<<2)|(start<<1)|end;
}
}

extern "C" const char* pf_raw_error() { return error.c_str(); }

extern "C" void* pf_raw_create(std::uint64_t divisor_count,const U* divisors,
                                std::uint64_t entry_count,const int* lengths,
                                const int* letters,const I* fields,U maximum_bulk) {
    Context* context = nullptr;
    try {
        context = new Context;
        if (maximum_bulk >= 32) throw std::invalid_argument("Bulk cap exceeds 5-bit trace-local format");
        context->maximum_bulk = maximum_bulk;
        for (U i=0;i<divisor_count;++i) {
            if (divisors[i] >= (U(1)<<27)) throw std::invalid_argument("Scalar exponent code exceeds native 27-bit format");
            context->divisors.insert(divisors[i]);
        }
        U offset=0;
        for (U i=0;i<entry_count;++i) {
            int length=lengths[i];
            if (length<1 || length>3) throw std::invalid_argument("Only the registered one-, two- and three-letter Pfaffian paths are supported");
            std::string word;
            for (int j=0;j<length;++j) {
                int x=letters[offset++];
                if (x<0 || x>4) throw std::invalid_argument("Not a native first-jet colour label");
                word.push_back(static_cast<char>(x));
            }
            const I* f=fields+6*i;
            if (f[0]<0 || f[0]>3 || f[1]<0 || f[1]>=256 || f[2]<0 || U(f[2])>=(U(1)<<27) || f[3]<0 || f[3]>=4 || f[4]<0 || f[4]>=32)
                throw std::invalid_argument("Catalog lies outside the registered marker/path format");
            context->catalog[word].push_back({int(f[0]),U(f[1]),U(f[2]),U(f[3]),U(f[4]),f[5]});
            context->maximum=std::max(context->maximum,unsigned(length));
        }
        error.clear();
        return context;
    } catch (const std::exception& e) {
        delete context;error=e.what();return nullptr;
    }
}

extern "C" void pf_raw_destroy(void* pointer) { delete static_cast<Context*>(pointer); }

extern "C" int pf_raw_evaluate(void* pointer,int length,const int* letters,
                               const Row** output,std::uint64_t* count) {
    try {
        auto& context=*static_cast<Context*>(pointer);
        if(length<1 || length>31) throw std::invalid_argument("Raw word length must be in [1,31]");
        std::string word;
        for(int i=0;i<length;++i) {
            if(letters[i]<0 || letters[i]>4) throw std::invalid_argument("Not a native first-jet colour label");
            word.push_back(static_cast<char>(letters[i]));
        }
        std::vector<Polynomial> states(length+1);
        states[0].emplace(state(0,0,0,0,0,0,0),1);
        states[0].emplace(state(1,1,0,0,0,0,0),1);
        for(int offset=0;offset<length;++offset) {
            for(unsigned size=1;size<=std::min(context.maximum,unsigned(length-offset));++size) {
                auto catalog=context.catalog.find(word.substr(offset,size));
                if(catalog==context.catalog.end()) continue;
                for(const auto& entry:catalog->second) {
                    for(const auto& item:states[offset]) {
                        U key=item.first; I value=item.second;
                        if(!value)continue;
                        unsigned end=key&1,start=(key>>1)&1;
                        U tiles=(key>>2)&31,bulk=(key>>7)&31,used=(key>>12)&3,mask=(key>>14)&255,weight=key>>22;
                        if((mask&entry.mask) || (used&entry.used) || bulk+entry.bulk>context.maximum_bulk)continue;
                        U combined=weight+entry.weight;
                        if(combined>=(U(1)<<27) || !context.divisors.count(combined))continue;
                        int sign=exterior(mask,entry.mask);
                        for(const auto& matrix:matrices[entry.matrix]) if(unsigned(matrix.left)==end) {
                            U target=state(start,matrix.right,mask|entry.mask,combined,used|entry.used,bulk+entry.bulk,tiles+1);
                            __int128 contribution=static_cast<__int128>(value)*matrix.coefficient*entry.coefficient*sign;
                            add(states[offset+size],target,contribution);
                        }
                    }
                }
            }
            states[offset].clear();
        }
        Polynomial closed;
        for(const auto& item:states[length]) {
            U key=item.first;
            if((key&1)==((key>>1)&1)) add(closed,key>>2,item.second);
        }
        context.result.clear();
        for(const auto& item:closed) if(item.second) {
            U key=item.first;
            context.result.push_back({(key>>12)&255,key>>20,(key>>10)&3,(key>>5)&31,key&31,item.second});
        }
        std::sort(context.result.begin(),context.result.end(),[](const Row& a,const Row& b){
            if(a.mask!=b.mask)return a.mask<b.mask;
            if(a.weight!=b.weight)return a.weight<b.weight;
            if(a.used!=b.used)return a.used<b.used;
            if(a.bulk!=b.bulk)return a.bulk<b.bulk;
            return a.count<b.count;
        });
        *output=context.result.data();*count=context.result.size();error.clear();return 0;
    } catch(const std::exception& e) {error=e.what();*output=nullptr;*count=0;return -1;}
}
