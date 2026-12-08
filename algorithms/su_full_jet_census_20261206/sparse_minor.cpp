// Lexicographic row and column rank profiles of sparse native differentials.
#include <algorithm>
#include <cstdint>
#include <new>
#include <utility>
#include <vector>

namespace {
constexpr std::int64_t prime = 1000003;

int residue(std::int64_t value) {
    value %= prime;
    return static_cast<int>(value < 0 ? value+prime : value);
}

int inverse(int value) {
    std::int64_t x = value, y = 1;
    for (int e = prime-2; e; e >>= 1) {
        if (e & 1) y = y*x % prime;
        x = x*x % prime;
    }
    return static_cast<int>(y);
}
}

extern "C" int sparse_minor(int height, int width, int entries, const int *offsets,
                            const int *indices, const int *values, int *rows,
                            int *columns, int *determinant) {
    // For each row the delayed sum has at most height terms less than prime^2.
    if (height < 0 || height > 8000000 || width < 0 || entries < 0
            || offsets[0] || offsets[width] != entries) return -1;
    try {
        using Entry = std::pair<int,int>;
        std::vector<std::vector<Entry>> tails(height);
        std::vector<bool> occupied(height, false);
        std::vector<std::int64_t> column(height);
        int rank = 0, det = 1;
        for (int j = 0; j < width; ++j) {
            if (offsets[j] > offsets[j+1] || offsets[j+1] > entries) return -1;
            std::fill(column.begin(), column.end(), 0);
            for (int k = offsets[j]; k < offsets[j+1]; ++k) {
                int i = indices[k], value = values[k];
                if (i < 0 || i >= height || value <= 0 || value >= prime || column[i]) return -1;
                column[i] = value;
            }
            for (int i = 0; i < height; ++i) {
                if (!column[i]) continue;
                const int coefficient = residue(column[i]);
                if (!coefficient) continue;
                if (occupied[i]) {
                    for (const auto &term : tails[i])
                        column[term.first] -= static_cast<std::int64_t>(coefficient)*term.second;
                    continue;
                }
                occupied[i] = true;
                const int scale = inverse(coefficient);
                for (int k = i+1; k < height; ++k) {
                    if (!column[k]) continue;
                    const int value = residue(column[k]);
                    if (value) tails[i].emplace_back(k,static_cast<std::int64_t>(scale)*value % prime);
                }
                // Reordering the leading rows into increasing order contributes this sign.
                if (std::count_if(rows,rows+rank,[i](int k){return k > i;}) & 1) det = prime-det;
                det = static_cast<int>(static_cast<std::int64_t>(det)*coefficient % prime);
                rows[rank] = i;
                columns[rank++] = j;
                break;
            }
        }
        std::sort(rows,rows+rank);
        *determinant = det;
        return rank;
    } catch (const std::bad_alloc &) {
        return -2;
    }
}
