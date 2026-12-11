// Coefficients of multitraces in the independent entries of traceless matrices.
#include <cstddef>
#include <cstdint>

namespace {
constexpr int max_length = 30;

struct Coefficient {
    int colours, length;
    const std::uint8_t *word;
    const std::uint32_t *coordinates;
    unsigned odd, matching[max_length]{}, repeated{};

    std::int64_t visit(int pos, unsigned used, int first, int current) const {
        if (pos == length) return 1;
        const unsigned letter = word[pos] >> 1;
        const bool end = word[pos] & 1;
        unsigned choices = matching[letter] & ~used;
        std::int64_t value = 0;
        while (choices) {
            const unsigned bit = choices & -choices;
            choices -= bit;
            if ((bit & repeated) && !(used & (bit >> 1))) continue;
            const int slot = __builtin_ctz(bit);
            const int row = coordinates[slot] / colours;
            const int col = coordinates[slot] % colours;
            const bool negate = (odd & bit) && __builtin_parity((used & odd) >> (slot + 1));
            const auto term = [&](int a, int b) -> std::int64_t {
                if (current >= 0 && current != a) return 0;
                const int start = current < 0 ? a : first;
                if (end && b != start) return 0;
                return visit(pos + 1, used | bit, end ? -1 : start, end ? -1 : b);
            };
            std::int64_t entry = term(row,col);
            if (row == col) entry -= term(colours-1,colours-1);
            value += negate ? -entry : entry;
        }
        return value;
    }
};
}

extern "C" int trace_coefficients(int colours, int length, int words, int samples,
                                  const std::uint8_t *labels, unsigned odd,
                                  const std::uint8_t *traces, const std::uint32_t *monomials,
                                  std::int64_t *result) {
    if (colours < 3 || colours > 65535 || length < 1 || length > max_length
            || words < 0 || samples < 0 || (odd >> length)) return 1;
    Coefficient c{};
    c.colours = colours;
    c.length = length;
    c.odd = odd;
    for (int j = 0; j < length; ++j) {
        if (labels[j] >= length) return 2;
        c.matching[labels[j]] |= 1u << j;
    }
    for (int k = 0; k < words; ++k) {
        const auto *word = traces + static_cast<std::size_t>(k)*length;
        if (!(word[length-1] & 1)) return 3;
        for (int j = 0; j < length; ++j) if ((word[j] >> 1) >= length) return 3;
    }
    for (int i = 0; i < samples; ++i) {
        c.coordinates = monomials + static_cast<std::size_t>(i)*length;
        c.repeated = 0;
        for (int j = 0; j < length; ++j) {
            const std::uint32_t site = c.coordinates[j];
            if (site >= std::uint64_t(colours)*colours-1) return 4;
            if (j && labels[j] == labels[j-1]) {
                if (c.coordinates[j-1] > site) return 4;
                if (site == c.coordinates[j-1]) {
                    if (odd & (1u << j)) return 4;
                    c.repeated |= 1u << j;
                }
            }
        }
        for (int k = 0; k < words; ++k) {
            c.word = traces + static_cast<std::size_t>(k)*length;
            result[static_cast<std::size_t>(i)*words+k] = c.visit(0,0,-1,-1);
        }
    }
    return 0;
}
