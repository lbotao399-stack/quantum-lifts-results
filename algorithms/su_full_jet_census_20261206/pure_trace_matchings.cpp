// Polarize odd trace words into permutations, then join the ends of colour edges.
#include <algorithm>
#include <array>
#include <cstdint>
#include <stdexcept>
#include <vector>

namespace {
using Slots = std::array<int, 10>;

struct Frame {
    int n, length, count;
    std::vector<int> word, multiplicity;

    int index(const Slots& action) const {
        int used = 0, rank = 0;
        for (int i = 0; i < length; ++i) {
            int bit = 1 << action[i];
            rank = rank * (length-i) + action[i] - __builtin_popcount(used & (bit-1));
            used |= bit;
        }
        return rank;
    }

    Frame(int n_, int y, int w, const uint8_t* labels, const uint8_t* traces)
        : n(n_), length(y), count(w) {
        if (n < 2 || n > 5 || y < 2 || y > 10 || w <= 0)
            throw std::invalid_argument("unsupported frame");
        int size = 1;
        for (int i = 1; i <= y; ++i) size *= i;
        word.assign(size, -1);
        multiplicity.assign(size, 0);
        for (int j = 0; j < w; ++j) {
            const uint8_t* trace = traces+j*y;
            Slots next{}, slots{};
            int first = 0;
            for (int k = 0; k < y; ++k) {
                if (trace[k] & 1) { next[k] = first; first = k+1; }
                else next[k] = k+1;
            }
            if (first != y) throw std::invalid_argument("incomplete trace");
            auto assign = [&](auto&& self, int k, int used, int sign) -> void {
                if (k == y) {
                    Slots action{};
                    for (int i = 0; i < y; ++i) action[slots[i]] = slots[next[i]];
                    const int at = index(action);
                    if (word[at] != -1 && word[at] != j)
                        throw std::invalid_argument("duplicate cyclic trace");
                    word[at] = j;
                    multiplicity[at] += sign;
                    return;
                }
                for (int s = 0; s < y; ++s) {
                    if ((used & (1<<s)) || labels[s] != (trace[k]>>1)) continue;
                    slots[k] = s;
                    self(self,k+1,used|(1<<s),__builtin_parity(used>>(s+1)) ? -sign : sign);
                }
            };
            assign(assign,0,0,1);
        }
    }

    void evaluate(const uint8_t* sites, int32_t* values) const {
        std::fill(values,values+count,0);
        Slots starts{}, ends{}, action{};
        auto edge = [&](auto&& self, int i, int sign) -> void {
            if (i < length) {
                starts[i] = sites[i]/n;
                ends[i] = sites[i]%n;
                self(self,i+1,sign);
                if (starts[i] == ends[i]) {
                    starts[i] = ends[i] = n-1;
                    self(self,i+1,-sign);
                }
                return;
            }
            std::array<int,5> mask{}, balance{};
            for (int k = 0; k < length; ++k) {
                mask[starts[k]] |= 1<<k;
                ++balance[starts[k]];
                --balance[ends[k]];
            }
            for (int k = 0; k < n; ++k) if (balance[k]) return;
            auto join = [&](auto&& visit, int k, int used) -> void {
                if (k == length) {
                    int at = index(action);
                    if (word[at] >= 0) values[word[at]] += sign*multiplicity[at];
                    return;
                }
                int choices = mask[ends[k]] & ~used & ~(1<<k); // Tr X vanishes.
                while (choices) {
                    int bit = choices & -choices;
                    choices -= bit;
                    action[k] = __builtin_ctz(bit);
                    visit(visit,k+1,used|bit);
                }
            };
            join(join,0,0);
        };
        edge(edge,0,1);
    }
};
}

extern "C" void* pure_frame(int n, int y, int w, const uint8_t* labels, const uint8_t* traces) {
    try { return new Frame(n,y,w,labels,traces); } catch (...) { return nullptr; }
}
extern "C" int pure_rows(const void* handle, int number, const uint8_t* sites, int32_t* result) {
    if (!handle || number < 0) return 1;
    const auto& frame = *static_cast<const Frame*>(handle);
    for (int k = 0; k < number; ++k) {
        const auto* row = sites+k*frame.length;
        for (int i = 0; i < frame.length; ++i)
            if (row[i] >= frame.n*frame.n-1) return 2;
        frame.evaluate(row,result+k*frame.count);
    }
    return 0;
}
extern "C" void pure_release(void* handle) { delete static_cast<Frame*>(handle); }
