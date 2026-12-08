// Bracket columns in the (2,2,1) scalar Schur module, in the dual colour basis.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <map>
#include <stdexcept>
#include <unordered_map>
#include <vector>

using Weight = std::array<int,4>;
using Slots = std::array<int,5>;
using Pair = std::array<int,2>;
using Row = std::unordered_map<uint32_t,int>;
using Entry = std::pair<uint32_t,int>;
constexpr int colours = 52;
constexpr int modulus = 1000003;

static void project(const Slots& slots, int coefficient, Row& row) {
    // Rows (0,3),(1,4),(2); columns (0,1,2),(3,4).
    for (int flips = 0; flips < 4; ++flips) {
        Slots x = slots;
        if (flips & 1) std::swap(x[0], x[3]);
        if (flips & 2) std::swap(x[1], x[4]);
        int sign = 1;
        for (auto pair : {Pair{0,1}, Pair{1,2}, Pair{0,1}, Pair{3,4}}) {
            if (x[pair[0]] > x[pair[1]]) {
                std::swap(x[pair[0]], x[pair[1]]);
                sign = -sign;
            }
        }
        if (x[0] == x[1] || x[1] == x[2] || x[3] == x[4]) continue;
        uint32_t key = 0;
        for (int colour : x) key = (key << 6) | unsigned(colour);
        row[key] += sign * coefficient;
    }
}

struct Placement {
    int second;
    std::array<int,3> permutation;
};

static Slots place(const std::array<int,3>& spectators, const Placement& p) {
    Slots slots{};
    slots[p.second == 1 ? 2 : 1] = spectators[p.permutation[0]];
    slots[3] = spectators[p.permutation[1]];
    slots[4] = spectators[p.permutation[2]];
    return slots;
}

static int residue(int64_t v) {
    return int((v % modulus + modulus) % modulus);
}

static int inverse(int x) {
    int result = 1;
    for (int power = modulus-2; power; power >>= 1) {
        if (power & 1) result = residue(int64_t(result)*x);
        x = residue(int64_t(x)*x);
    }
    return result;
}

static std::vector<Placement> independent_placements(bool equal01, bool equal12) {
    // Select columns with two formal bracket outputs, before inserting colour.
    // Specialization can only add dependence. The final native rank is also
    // checked against all four unprojected rational rank calculations.
    const std::array<int,3> labels{2,equal01 ? 2 : 3,equal12 ? (equal01 ? 2 : 3) : 4};
    std::map<uint32_t,std::map<uint32_t,int>> basis;
    std::vector<Placement> chosen;
    std::array<int,3> order{0,1,2};
    do {
        for (int second : {1,2}) {
            Placement p{second,order};
            Slots slots = place(labels,p);
            Row terms;
            slots[0] = 0; slots[second] = 1;
            project(slots,1,terms);
            std::swap(slots[0],slots[second]);
            project(slots,-1,terms);
            std::map<uint32_t,int> row;
            for (const auto& [j,v] : terms) if (v) row[j] = residue(v);
            while (!row.empty()) {
                auto [first,c] = *row.begin();
                const auto previous = basis.find(first);
                if (previous == basis.end()) {
                    const int factor = inverse(c);
                    for (auto& entry : row) entry.second = residue(int64_t(entry.second)*factor);
                    basis.emplace(first,std::move(row));
                    chosen.push_back(p);
                    break;
                }
                for (const auto& [j,v] : previous->second) {
                    int value = residue(row[j]-int64_t(c)*v);
                    if (value) row[j] = value;
                    else row.erase(j);
                }
            }
        }
    } while (std::next_permutation(order.begin(),order.end()));
    return chosen;
}

static void write_uint(uint32_t value) {
    for (int shift = 0; shift < 32; shift += 8) std::cout.put(char((value >> shift) & 255));
}

int main() {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    Weight wanted{};
    std::array<Weight,colours> weights{};
    for (int& n : wanted) std::cin >> n;
    for (auto& w : weights)
        for (int& n : w) std::cin >> n;
    std::array<std::vector<std::array<int,3>>,colours> brackets;
    int count;
    std::cin >> count;
    for (int k = 0; k < count; ++k) {
        int i,j,h,c;
        std::cin >> i >> j >> h >> c;
        if (!std::cin || i < 0 || i >= j || j >= colours || h < 0 || h >= colours || !c)
            throw std::runtime_error("invalid native bracket");
        for (int q = 0; q < 4; ++q)
            if (weights[i][q] + weights[j][q] != weights[h][q])
                throw std::runtime_error("inhomogeneous bracket");
        brackets[h].push_back({i,j,c});
    }
    std::map<Weight,std::vector<Pair>> pairs;
    for (int i = 0; i < colours; ++i)
        for (int j = 0; j < colours; ++j) {
            Weight sum{};
            for (int k = 0; k < 4; ++k) sum[k] = weights[i][k] + weights[j][k];
            pairs[sum].push_back({i,j});
        }
    std::vector<std::vector<Entry>> rows;
    std::unordered_map<uint32_t,uint32_t> coordinates;
    std::array<std::vector<Placement>,4> placements;
    for (int k = 0; k < 4; ++k) placements[k] = independent_placements(k&1,k&2);
    for (const auto& [w,first] : pairs) {
        Weight rem{};
        for (int k = 0; k < 4; ++k) rem[k] = wanted[k] - w[k];
        const auto next = pairs.find(rem);
        if (next == pairs.end()) continue;
        for (const auto& [h,s] : first)
            for (const auto& [t,u] : next->second) {
                if (s > t || t > u) continue;
                // The row group and simultaneous exchange of the two long rows leave
                // two nonzero pair placements before reducing the spectator permutations.
                for (const Placement& p : placements[(s == t) + 2*(t == u)]) {
                    const int second = p.second;
                    Slots slots = place({s,t,u},p);
                    Row row;
                    for (const auto& [i,j,c] : brackets[h]) {
                        slots[0] = i;
                        slots[second] = j;
                        project(slots, c, row);
                        std::swap(slots[0], slots[second]);
                        project(slots, -c, row);
                    }
                    std::vector<Entry> entries;
                    for (const auto& [key,value] : row) {
                        if (!value) continue;
                        const auto id = coordinates.emplace(key,coordinates.size()).first->second;
                        entries.emplace_back(id,(value % modulus + modulus) % modulus);
                    }
                    if (!entries.empty()) rows.push_back(std::move(entries));
                }
            }
    }
    write_uint(rows.size());
    write_uint(coordinates.size());
    for (const auto& row : rows) {
        write_uint(row.size());
        for (const auto& [j,value] : row) {
            write_uint(j);
            write_uint(value);
        }
    }
}
