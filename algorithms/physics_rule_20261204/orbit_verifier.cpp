// Exact, independent count of the literal monomial-orbit basis.
// No permutation characters, partitions, Schur functions or rule.py input.
// Each type (a,b,c) is one eigenvalue's monomial. A multiset of N such
// types labels precisely one S_N orbit of polynomial monomials.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

using U = std::uint64_t;

static U choose(int n, int k) {
    if (k < 0 || k > n) return 0;
    k = std::min(k,n-k);
    __uint128_t value=1;
    for (int i=1;i<=k;++i) {
        value=value*(n-k+i)/i;
        if (value>std::numeric_limits<U>::max())
            throw std::overflow_error("binomial bound overflow");
    }
    return static_cast<U>(value);
}

int main(int argc,char** argv) {
    try {
        if (argc<3) throw std::invalid_argument("usage: orbit_verifier N m [m ...]");
        int N=std::stoi(argv[1]);
        if (N<4 || N>6) throw std::invalid_argument("registered groups: SU4, SU5, SU6");
        std::vector<int> requested;
        for(int i=2;i<argc;++i) {
            int m=std::stoi(argv[i]);
            if(m<1 || m>100) throw std::invalid_argument("charge outside bounded verifier");
            requested.push_back(m);
        }
        const int limit=*std::max_element(requested.begin(),requested.end())+2;
        const int side=limit+1;
        const std::size_t cube=std::size_t(side)*side*side;
        const U single_bound=choose(limit+N-1,N-1);
        const __uint128_t total_bound=__uint128_t(single_bound)*single_bound*single_bound;
        if(total_bound>std::numeric_limits<std::int64_t>::max()/48)
            throw std::overflow_error("use arbitrary precision beyond certified integer bound");
        const U bound=static_cast<U>(total_bound);
        std::vector<U> counts((N+1)*cube,0);
        auto at=[&](int n,int a,int b,int c)->U& {
            return counts[std::size_t(n)*cube+(std::size_t(a)*side+b)*side+c];
        };
        // Zero types fill the unused eigenvalue slots uniquely.
        for(int n=0;n<=N;++n) at(n,0,0,0)=1;
        U additions=0;
        for(int a=0;a<=limit;++a) for(int b=0;b<=limit;++b)
        for(int c=0;c<=limit;++c) {
            if(a+b+c==0) continue;
            // Ascending n implements unlimited multiplicity of this type.
            for(int n=1;n<=N;++n) for(int i=a;i<=limit;++i)
            for(int j=b;j<=limit;++j) for(int k=c;k<=limit;++k) {
                U increment=at(n-1,i-a,j-b,k-c);
                U& entry=at(n,i,j,k);
                if(increment>bound-entry) throw std::overflow_error("orbit count bound violated");
                entry+=increment;
                ++additions;
            }
        }
        auto weight=[&](int a,int b,int c)->std::int64_t {
            if(a<0 || b<0 || c<0) return 0;
            if(a>limit || b>limit || c>limit) throw std::logic_error("missing weight");
            return static_cast<std::int64_t>(at(N,a,b,c));
        };
        auto traceless_weight=[&](int a,int b,int c)->std::int64_t {
            std::int64_t answer=0;
            for(int mask=0;mask<8;++mask) {
                int bits=__builtin_popcount(static_cast<unsigned>(mask));
                answer+=(bits%2?-1:1)*weight(a-(mask&1),b-((mask>>1)&1),c-((mask>>2)&1));
            }
            if(answer<0) throw std::logic_error("negative complete traceless weight multiplicity");
            return answer;
        };
        std::cout<<"{\"method\":\"literal monomial-multiset counting and exact trace/raising character subtraction\","
                 <<"\"colours\":"<<N<<",\"box_limit\":"<<limit
                 <<",\"integer_entry_bound\":"<<bound
                 <<",\"integer_additions\":"<<additions
                 <<",\"table_entries\":"<<counts.size()<<",\"sectors\":[";
        for(std::size_t q=0;q<requested.size();++q) {
            int m=requested[q];
            std::array<int,3> permutation={0,1,2},rho={2,1,0};
            std::int64_t multiplicity=0;
            if(q) std::cout<<',';
            std::cout<<"{\"m\":"<<m<<",\"Y\":"<<3*m<<",\"j\":"<<6*m<<",\"weyl_terms\":[";
            int step=0;
            do {
                int inversions=0;
                for(int i=0;i<3;++i) for(int j=i+1;j<3;++j)
                    inversions+=(permutation[i]>permutation[j]);
                int phase=inversions%2?-1:1;
                std::array<int,3> w;
                for(int i=0;i<3;++i) w[i]=m+rho[i]-rho[permutation[i]];
                auto value=traceless_weight(w[0],w[1],w[2]);
                multiplicity+=phase*value;
                if(step++) std::cout<<',';
                std::cout<<"{\"weight\":["<<w[0]<<','<<w[1]<<','<<w[2]<<"],\"sign\":"<<phase
                         <<",\"traceless_weight_multiplicity\":"<<value<<",\"trace_removal_terms\":[";
                for(int mask=0;mask<8;++mask) {
                    if(mask) std::cout<<',';
                    std::cout<<weight(w[0]-(mask&1),w[1]-((mask>>1)&1),w[2]-((mask>>2)&1));
                }
                std::cout<<"]}";
            } while(std::next_permutation(permutation.begin(),permutation.end()));
            if(multiplicity<0) throw std::logic_error("negative full singlet multiplicity");
            std::cout<<"],\"complete_classical_multiplicity\":"<<multiplicity
                     <<",\"complete_formal_survivor_multiplicity\":"<<multiplicity<<"}";
        }
        std::cout<<"]}\n";
        return 0;
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
