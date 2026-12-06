// Evaluate a projected multitrace polynomial in the original 3-colour exterior frame.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <map>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

namespace {
using Integer = std::int64_t;
using Vector = double __attribute__((vector_size(16)));
constexpr int pairs = 4;
constexpr int tile = 2 * pairs;
using Word = std::string;
using Terms = std::map<Word, Integer>;
using Edge = std::tuple<int, int, Integer>;
thread_local std::string error;

Integer residue(Integer x, int p) {
    x %= p;
    return x < 0 ? x + p : x;
}

struct Trace {
    Word kinds, letters;
    int odd;
    auto key() const { return std::make_tuple(letters.size(), kinds, letters); }
};

Trace rotate_trace(Word letters, const int* kind, const int* parity, int& sign) {
    Word kinds;
    int odd = 0;
    for (unsigned char c : letters) {
        kinds.push_back(static_cast<char>(kind[c]));
        odd += parity[c];
    }
    Trace best{kinds, letters, odd};
    int prefix = 0, best_sign = 1;
    for (std::size_t i = 1; i < letters.size(); ++i) {
        prefix += parity[static_cast<unsigned char>(letters[i-1])];
        Trace candidate{kinds.substr(i) + kinds.substr(0,i),
                        letters.substr(i) + letters.substr(0,i), odd};
        int factor = (prefix * (odd-prefix)) % 2 ? -1 : 1;
        if (candidate.key() < best.key()) {
            best = std::move(candidate);
            best_sign = factor;
        } else if (candidate.key() == best.key() && factor != best_sign) {
            best_sign = 0;
        }
    }
    sign *= best_sign;
    return best;
}

struct Input {
    int prime, degree, k, points, pitch, letters;
    const int *parity, *kinds, *frame_offsets;
    const double* frame;
    std::vector<std::vector<int>> masks, index;
    struct Split { int left, right, sign; };
    std::vector<std::vector<std::vector<Split>>> split;
    std::map<Integer,Integer> inverses;

    void exterior() {
        masks.resize(degree+1);
        index.assign(degree+1,std::vector<int>(1u << k,-1));
        split.resize(degree+1);
        // Increasing tuples, in exactly the order of itertools.combinations(range(k), d).
        auto append = [&](auto&& self, int d, int at, int left, int mask) -> void {
            if (!left) {
                index[d][mask] = static_cast<int>(masks[d].size());
                masks[d].push_back(mask);
                return;
            }
            for (int i=at; i<=k-left; ++i) self(self,d,i+1,left-1,mask | (1<<i));
        };
        for (int d=0; d<=degree; ++d) {
            append(append,d,0,d,0);
            for (int mask : masks[d]) {
                std::vector<Split> entries;
                for (int i=0; i<k; ++i) if (mask & (1<<i)) {
                    int preceding = __builtin_popcount(static_cast<unsigned>(mask & ((1<<i)-1)));
                    entries.push_back({i,index[d-1][mask ^ (1<<i)],preceding%2 ? -1 : 1});
                }
                split[d].push_back(std::move(entries));
            }
        }
    }

    Integer inverse(Integer v) {
        auto found = inverses.find(v);
        if (found != inverses.end()) return found->second;
        Integer value=1, base=v;
        for (int e=prime-2; e; e>>=1) {
            if (e&1) value=value*base%prime;
            base=base*base%prime;
        }
        if (value*v%prime != 1) throw std::runtime_error("noninvertible coefficient");
        return inverses[v]=value;
    }

    std::map<std::vector<int>,Terms> collect(int count, const Integer* offsets,
                       const unsigned char* bytes, const Integer* coefficients) const {
        std::map<std::vector<int>,Terms> result;
        for (int i=0; i<count; ++i) {
            std::vector<Trace> traces;
            Word current;
            int sign=1, odd=0;
            for (Integer j=offsets[i]; j<offsets[i+1]; ++j) {
                int c=bytes[j];
                if (c > letters) throw std::runtime_error("unknown letter");
                if (c) {
                    current.push_back(static_cast<char>(c));
                    odd+=parity[c];
                } else {
                    if (current.size()<2) throw std::runtime_error("short native trace");
                    traces.push_back(rotate_trace(current,kinds,parity,sign));
                    current.clear();
                }
            }
            if (!current.empty() || traces.empty() || odd!=degree)
                throw std::runtime_error("invalid exterior degree or trace delimiter");
            for (std::size_t a=0; a<traces.size(); ++a) if (traces[a].odd%2)
                for (std::size_t b=a+1; b<traces.size(); ++b) if (traces[b].odd%2) {
                    if (traces[a].key()>traces[b].key()) sign=-sign;
                    if (traces[a].key()==traces[b].key()) sign=0;
                }
            if (!sign) continue;
            std::sort(traces.begin(),traces.end(),[](const Trace& a,const Trace& b){return a.key()<b.key();});
            std::vector<int> lengths;
            Word word;
            for (const Trace& t:traces) {
                lengths.push_back(static_cast<int>(t.letters.size()));
                word+=t.letters;
            }
            auto& polynomial=result[lengths];
            Integer v=residue(polynomial[word]+sign*coefficients[i],prime);
            if (v) polynomial[word]=v; else polynomial.erase(word);
        }
        return result;
    }
};

struct State {
    int degree;
    std::size_t offset, width;
    std::vector<std::pair<std::size_t,double>> terms;
};
struct Product { int letter, child, degree; std::size_t offset; };
struct Level {
    bool scalar_in=false, scalar_out=false;
    std::vector<State> states;
    std::vector<Product> products;
    std::map<std::pair<int,int>,int> product_index;
    std::map<std::vector<Edge>,int> state_index;
    std::size_t state_size=0, product_size=0;
};

// Components are stored in balanced residues. Every intermediate integer in a
// multiplication, a weighted sum, and the reduction below is exactly representable.
inline Vector reduce(Vector x, double p) {
    const Vector reciprocal={1./p,1./p};
    const Vector shift={6755399441055744.,6755399441055744.};
    Vector quotient=(x*reciprocal+shift)-shift;
    return x-quotient*p;
}

struct Program {
    Input& in;
    std::vector<Level> levels;
    Integer scale=0;
    int root=-1;
    using Iter=Terms::const_iterator;

    std::pair<int,Integer> build(std::size_t d, Iter first, Iter last) {
        if (d+1==levels.size()) return {0,first->second};
        std::vector<Edge> edges;
        for (auto begin=first; begin!=last;) {
            auto end=begin;
            unsigned char letter=begin->first[d];
            do { ++end; } while (end!=last && static_cast<unsigned char>(end->first[d])==letter);
            auto child=build(d+1,begin,end);
            edges.emplace_back(letter,child.first,child.second);
            begin=end;
        }
        Integer factor=std::get<2>(edges.front()), inverse=in.inverse(factor);
        for (auto& edge:edges) std::get<2>(edge)=std::get<2>(edge)*inverse%in.prime;
        Level& layer=levels[d];
        auto [position,fresh]=layer.state_index.emplace(edges,static_cast<int>(layer.states.size()));
        if (!fresh) return {position->second,factor};
        State state{-1,layer.state_size,0,{}};
        const Level& next=levels[d+1];
        for (auto [letter,child,c]:edges) {
            int degree=next.states.at(child).degree+in.parity[letter];
            if (degree>in.degree || (state.degree>=0 && state.degree!=degree))
                throw std::runtime_error("inhomogeneous suffix");
            state.degree=degree;
            state.width=in.masks[degree].size()*(layer.scalar_out ? 1 : 9)*pairs;
            auto [op,added]=layer.product_index.emplace(std::make_pair(letter,child),
                                                        static_cast<int>(layer.products.size()));
            if (added) {
                layer.products.push_back({letter,child,degree,layer.product_size});
                layer.product_size+=state.width;
            }
            double coefficient=static_cast<double>(c>in.prime/2 ? c-in.prime : c);
            state.terms.emplace_back(layer.products[op->second].offset,coefficient);
        }
        layer.state_size+=state.width;
        layer.states.push_back(std::move(state));
        return {position->second,factor};
    }

    Program(Input& context,const std::vector<int>& lengths,const Terms& terms):in(context) {
        levels.resize(terms.begin()->first.size()+1);
        std::size_t start=0;
        for (int n:lengths) {
            levels[start].scalar_out=true;
            levels[start+n-1].scalar_in=true;
            start+=n;
        }
        levels.back().states.push_back({0,0,pairs,{}});
        levels.back().state_size=pairs;
        std::tie(root,scale)=build(0,terms.begin(),terms.end());
        for (Level& level:levels) {
            level.product_index.clear();
            level.state_index.clear();
        }
    }

    template<bool scalar_in,bool scalar_out> void multiply(
        const Product& op,const Vector* child,const Vector* letter,Vector* dest) const {
        const int right_size=scalar_in?1:9, out_size=scalar_out?1:9;
        for (std::size_t idx=0; idx<in.masks[op.degree].size(); ++idx) {
            Vector acc[out_size*pairs]{};
            auto add=[&](int l,int r,int sign) {
                const Vector* a=letter+l*9*pairs;
                const Vector* b=child+r*right_size*pairs;
                if constexpr (scalar_in) {
                    for (int e=0;e<9;++e) for (int h=0;h<pairs;++h)
                        acc[e*pairs+h]+=sign*a[e*pairs+h]*b[h];
                } else if constexpr (scalar_out) {
                    for (int i=0;i<3;++i) for (int j=0;j<3;++j) for (int h=0;h<pairs;++h)
                        acc[h]+=sign*a[(3*i+j)*pairs+h]*b[(3*j+i)*pairs+h];
                } else {
                    for (int i=0;i<3;++i) for (int j=0;j<3;++j) for (int k=0;k<3;++k)
                        for (int h=0;h<pairs;++h)
                            acc[(3*i+j)*pairs+h]+=sign*a[(3*i+k)*pairs+h]*b[(3*k+j)*pairs+h];
                }
            };
            if (in.parity[op.letter])
                for (auto s:in.split[op.degree][idx]) add(s.left,s.right,s.sign);
            else add(0,static_cast<int>(idx),1);
            for (int e=0;e<out_size*pairs;++e)
                dest[idx*out_size*pairs+e]=reduce(acc[e],in.prime);
        }
    }

    void evaluate(std::uint32_t* output,Integer* stats) const {
        std::size_t max_states=pairs,max_products=0;
        for (const auto& l:levels) {
            max_states=std::max(max_states,l.state_size);
            max_products=std::max(max_products,l.product_size);
            stats[1]+=l.states.size();
            stats[2]+=l.products.size();
        }
        std::size_t frame_size=(in.frame_offsets[in.letters]+9*(in.parity[in.letters]?in.k:1))*pairs;
        stats[3]=std::max(stats[3],static_cast<Integer>((2*max_states+max_products+frame_size)*sizeof(Vector)));
        std::vector<Vector> previous(max_states),current(max_states),products(max_products),frame(frame_size);
        double weight=static_cast<double>(scale>in.prime/2 ? scale-in.prime : scale);
        for (int point=0;point<in.points;point+=tile) {
            for (std::size_t r=0;r<frame.size()/pairs;++r)
                std::memcpy(&frame[r*pairs],in.frame+r*in.pitch+point,tile*sizeof(double));
            for (int h=0;h<pairs;++h) previous[h]=Vector{1.,1.};
            for (int d=static_cast<int>(levels.size())-2;d>=0;--d) {
                const Level& l=levels[d];
                for (const auto& op:l.products) {
                    auto child=previous.data()+levels[d+1].states[op.child].offset;
                    auto letter=frame.data()+in.frame_offsets[op.letter]*pairs;
                    auto part=products.data()+op.offset;
                    if (l.scalar_in) multiply<true,false>(op,child,letter,part);
                    else if (l.scalar_out) multiply<false,true>(op,child,letter,part);
                    else multiply<false,false>(op,child,letter,part);
                }
                for (const auto& state:l.states) {
                    auto dest=current.data()+state.offset;
                    std::memcpy(dest,products.data()+state.terms.front().first,state.width*sizeof(Vector));
                    if (state.terms.size()==1) continue;
                    for (std::size_t j=1;j<state.terms.size();++j) {
                        auto [offset,c]=state.terms[j];
                        for (std::size_t v=0;v<state.width;++v) dest[v]+=c*products[offset+v];
                    }
                    for (std::size_t v=0;v<state.width;++v) dest[v]=reduce(dest[v],in.prime);
                }
                current.swap(previous);
            }
            std::size_t subsets=in.masks[in.degree].size();
            const Vector* values=previous.data()+levels[0].states[root].offset;
            for (std::size_t c=0;c<subsets;++c) for (int h=0;h<pairs;++h) {
                Vector v=reduce(weight*values[c*pairs+h],in.prime);
                for (int n=0;n<2 && point+2*h+n<in.points;++n) {
                    auto& out=output[(point+2*h+n)*subsets+c];
                    out=static_cast<std::uint32_t>(residue(out+static_cast<Integer>(v[n]),in.prime));
                }
            }
        }
    }
};
}

extern "C" const char* trace_circuit_error() { return error.c_str(); }
extern "C" int trace_circuit(int prime,int degree,int k,int points,int pitch,int letters,
    const int* parity,const int* kinds,const int* frame_offsets,const double* frame,int count,
    const Integer* offsets,const unsigned char* bytes,const Integer* coefficients,
    std::uint32_t* output,Integer* stats) {
    try {
        if ((prime!=1000033 && prime!=1000003) || k<degree || degree<0 || k>8 ||
            points<=0 || pitch<((points+tile-1)/tile)*tile || letters<=0 || letters>255)
            throw std::runtime_error("unsupported evaluation frame");
        Input in{prime,degree,k,points,pitch,letters,parity,kinds,frame_offsets,frame,{},{},{},{}};
        in.exterior();
        std::fill_n(output,points*in.masks[degree].size(),0u);
        std::fill_n(stats,4,0);
        auto groups=in.collect(count,offsets,bytes,coefficients);
        for (const auto& [lengths,terms]:groups) if (!terms.empty()) {
            ++stats[0];
            Program(in,lengths,terms).evaluate(output,stats);
        }
        error.clear();
        return 0;
    } catch (const std::exception& e) {
        error=e.what();
        return -1;
    }
}
