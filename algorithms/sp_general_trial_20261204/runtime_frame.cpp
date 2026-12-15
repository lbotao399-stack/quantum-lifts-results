// Runtime-sized exact modular matrix/exterior evaluation.
// Generic dependency: this source contains no gauge rank, target weight,
// candidate, frame, prime selection, or previously computed mathematical data.
// The subset ordering and trace-prefix calculation agree with the public
// trace_frame_bmn_rank_threadsafe_v1.cpp; dimensions and modulus are runtime inputs.
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <initializer_list>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

using Integer = std::int64_t;
using Wide = __int128;
using UWide = unsigned __int128;

static std::size_t checked_product(std::initializer_list<std::size_t> factors) {
    std::size_t result = 1;
    for (const auto value : factors) {
        if (value && result > std::numeric_limits<std::size_t>::max() / value)
            throw std::runtime_error("frame allocation extent overflow");
        result *= value;
    }
    return result;
}

struct Pair { int left, right, sign; };
struct Polynomial { int degree; std::vector<Integer> values; };

struct Context {
    const int colours, k, points, maximum;
    const std::size_t matrix_entries;
    const Integer modulus;
    const int* parity;
    const std::uint64_t* offsets;
    const Integer* letters;
    std::vector<std::vector<unsigned>> masks;
    std::vector<std::unordered_map<unsigned, int>> indices;
    std::map<std::pair<int, int>, std::vector<std::vector<Pair>>> tables;

    void combinations(int next, int remaining, unsigned mask, std::vector<unsigned>& result) {
        if (!remaining) { result.push_back(mask); return; }
        for (int i = next; i <= k - remaining; ++i)
            combinations(i + 1, remaining - 1, mask | (1u << i), result);
    }

    Context(int size, int k0, int p0, int d0, int prime, const int* par,
            const std::uint64_t* off, const Integer* data, int letter_count)
        : colours(size), k(k0), points(p0), maximum(d0),
          matrix_entries(checked_product({std::size_t(size), std::size_t(size)})),
          modulus(prime), parity(par), offsets(off), letters(data) {
        masks.resize(maximum + 1);
        indices.resize(maximum + 1);
        for (int degree = 0; degree <= maximum; ++degree) {
            combinations(0, degree, 0, masks[degree]);
            for (unsigned i = 0; i < masks[degree].size(); ++i) indices[degree][masks[degree][i]] = int(i);
        }
        if (parity[0] != 0 || offsets[0] != 0)
            throw std::runtime_error("invalid letter sentinel");
        std::size_t expected = 0;
        for (int letter = 1; letter <= letter_count; ++letter) {
            if (parity[letter] < 0 || parity[letter] > 1 || parity[letter] > maximum)
                throw std::runtime_error("invalid letter parity");
            if (offsets[letter] != expected)
                throw std::runtime_error("noncanonical matrix offsets");
            const auto count = checked_product({std::size_t(points), masks[parity[letter]].size(), matrix_entries});
            if (expected > std::numeric_limits<std::size_t>::max() - count)
                throw std::runtime_error("combined matrix extent overflow");
            for (std::size_t i = 0; i < count; ++i)
                if (letters[expected + i] < 0 || letters[expected + i] >= modulus)
                    throw std::runtime_error("matrix residue outside declared modulus");
            expected += count;
        }
    }

    Integer residue(Wide value) const {
        value %= modulus;
        if (value < 0) value += modulus;
        return Integer(value);
    }

    bool fits_narrow(std::size_t terms) const {
        const UWide bound = UWide(terms) * UWide(modulus - 1) * UWide(modulus - 1);
        return bound <= UWide(std::numeric_limits<Integer>::max());
    }

    const std::vector<std::vector<Pair>>& table(int left, int right) {
        const auto key = std::make_pair(left, right);
        const auto old = tables.find(key);
        if (old != tables.end()) return old->second;
        const int total = left + right;
        if (left < 0 || right < 0 || total > maximum) throw std::runtime_error("exterior degree overflow");
        std::vector<std::vector<Pair>> result(masks[total].size());
        for (unsigned out = 0; out < masks[total].size(); ++out) {
            const unsigned mask = masks[total][out];
            unsigned sub = mask;
            while (true) {
                if (__builtin_popcount(sub) == left) {
                    const unsigned complement = mask ^ sub;
                    int inversions = 0;
                    for (int j = 0; j < k; ++j)
                        if (complement & (1u << j)) inversions += __builtin_popcount(sub >> (j + 1));
                    result[out].push_back({indices[left].at(sub), indices[right].at(complement),
                                           inversions % 2 ? -1 : 1});
                }
                if (!sub) break;
                sub = (sub - 1) & mask;
            }
        }
        return tables.emplace(key, std::move(result)).first->second;
    }

    Polynomial first(int letter) const {
        const int degree = parity[letter];
        const auto count = checked_product({std::size_t(points), masks[degree].size(), matrix_entries});
        const Integer* begin = letters + offsets[letter];
        return {degree, std::vector<Integer>(begin, begin + count)};
    }

    template<class Accumulator>
    void matrix_entry_product(const Polynomial& left, const Integer* right, int nleft,
                              int nright, int point, const std::vector<Pair>& pairs,
                              Integer* destination) const {
        std::vector<Accumulator> accum(matrix_entries, Accumulator(0));
        for (const auto& pair : pairs) {
            const Integer* a = left.values.data() + (std::size_t(point) * nleft + pair.left) * matrix_entries;
            const Integer* b = right + (std::size_t(point) * nright + pair.right) * matrix_entries;
            for (int row = 0; row < colours; ++row)
                for (int inner = 0; inner < colours; ++inner) {
                    const Accumulator factor = Accumulator(pair.sign) * a[std::size_t(row) * colours + inner];
                    for (int column = 0; column < colours; ++column)
                        accum[std::size_t(row) * colours + column] += factor * b[std::size_t(inner) * colours + column];
                }
        }
        for (std::size_t i = 0; i < matrix_entries; ++i) destination[i] = residue(Wide(accum[i]));
    }

    Polynomial matrix_letter(const Polynomial& left, int letter) {
        const int dl = left.degree, dr = parity[letter], degree = dl + dr;
        if (degree > maximum) throw std::runtime_error("trace degree overflow");
        const int nl = int(masks[dl].size()), nr = int(masks[dr].size()), no = int(masks[degree].size());
        const auto& pairs = table(dl, dr);
        const Integer* right = letters + offsets[letter];
        Polynomial result = {degree, std::vector<Integer>(checked_product({std::size_t(points), std::size_t(no), matrix_entries}))};
        for (int point = 0; point < points; ++point)
            for (int out = 0; out < no; ++out) {
                Integer* destination = result.values.data() + (std::size_t(point) * no + out) * matrix_entries;
                const auto terms = checked_product({pairs[out].size(), std::size_t(colours)});
                if (fits_narrow(terms))
                    matrix_entry_product<Integer>(left, right, nl, nr, point, pairs[out], destination);
                else
                    matrix_entry_product<Wide>(left, right, nl, nr, point, pairs[out], destination);
            }
        return result;
    }

    Polynomial trace(const Polynomial& value) const {
        Polynomial result = {value.degree, std::vector<Integer>(checked_product({std::size_t(points), masks[value.degree].size()}))};
        for (std::size_t i = 0; i < result.values.size(); ++i) {
            const Integer* a = value.values.data() + i * matrix_entries;
            Wide total = 0;
            for (int j = 0; j < colours; ++j) total += a[std::size_t(j) * (colours + std::size_t(1))];
            result.values[i] = residue(total);
        }
        return result;
    }

    template<class Accumulator>
    Integer scalar_entry_product(const Polynomial& left, const Polynomial& right, int nl, int nr,
                                 int point, const std::vector<Pair>& pairs) const {
        Accumulator value = 0;
        for (const auto& pair : pairs)
            value += Accumulator(pair.sign) * left.values[std::size_t(point) * nl + pair.left]
                   * right.values[std::size_t(point) * nr + pair.right];
        return residue(Wide(value));
    }

    Polynomial scalar_product(const Polynomial& left, const Polynomial& right) {
        const int degree = left.degree + right.degree;
        if (degree > maximum) throw std::runtime_error("product degree overflow");
        const int nl = int(masks[left.degree].size()), nr = int(masks[right.degree].size()), no = int(masks[degree].size());
        Polynomial result = {degree, std::vector<Integer>(checked_product({std::size_t(points), std::size_t(no)}))};
        const auto& pairs = table(left.degree, right.degree);
        for (int point = 0; point < points; ++point)
            for (int out = 0; out < no; ++out)
                result.values[std::size_t(point) * no + out] = fits_narrow(pairs[out].size())
                    ? scalar_entry_product<Integer>(left, right, nl, nr, point, pairs[out])
                    : scalar_entry_product<Wide>(left, right, nl, nr, point, pairs[out]);
        return result;
    }
};

thread_local std::string last_error;
extern "C" const char* trace_frame_error() { return last_error.c_str(); }
extern "C" int trace_frame_runtime_abi() { return 1; }

extern "C" int trace_frame_evaluate_runtime(int colours, int k, int points, int degree, int prime,
    int letter_count, const int* parity, const std::uint64_t* matrix_offsets, const Integer* matrices,
    int word_count, const std::uint64_t* word_offsets, const unsigned char* encoded, Integer* output) {
    try {
        if (colours < 1 || prime < 2 || points < 1 || degree < 0 || degree > 9 || k < degree || k > 14 ||
            letter_count < 0 || letter_count > 255 || word_count < 0)
            throw std::runtime_error("unsupported frame dimensions");
        if (!word_count) { last_error.clear(); return 0; }
        if (!letter_count || !parity || !matrix_offsets || !matrices || !word_offsets || !encoded || !output)
            throw std::runtime_error("missing frame buffer");
        Context context(colours, k, points, degree, prime, parity, matrix_offsets, matrices, letter_count);
        if (word_offsets[0] != 0) throw std::runtime_error("invalid word offset sentinel");
        std::vector<std::vector<std::string>> words(word_count);
        std::map<std::string, Polynomial> traces;
        for (int i = 0; i < word_count; ++i) {
            if (word_offsets[i] > word_offsets[i + 1] || word_offsets[i + 1] > std::numeric_limits<std::size_t>::max())
                throw std::runtime_error("invalid word offsets");
            std::string current;
            std::size_t found_degree = 0;
            for (auto position = word_offsets[i]; position < word_offsets[i + 1]; ++position) {
                const int id = encoded[position];
                if (id) {
                    if (id > letter_count) throw std::runtime_error("letter id outside alphabet");
                    current.push_back(char(id));
                    found_degree += parity[id];
                    if (found_degree > std::size_t(degree)) throw std::runtime_error("word degree overflow");
                } else {
                    if (current.size() < 2) throw std::runtime_error("short trace");
                    words[i].push_back(current);
                    traces.try_emplace(current, Polynomial{});
                    current.clear();
                }
            }
            if (!current.empty() || words[i].empty() || found_degree != std::size_t(degree))
                throw std::runtime_error("word shape or degree mismatch");
        }
        std::string previous;
        std::vector<Polynomial> matrix_stack;
        for (auto& item : traces) {
            const auto& word = item.first;
            std::size_t common = 0;
            while (common < std::min(word.size(), previous.size()) && word[common] == previous[common]) ++common;
            matrix_stack.resize(common);
            if (matrix_stack.empty()) { matrix_stack.push_back(context.first(static_cast<unsigned char>(word[0]))); common = 1; }
            for (std::size_t i = common; i < word.size(); ++i)
                matrix_stack.push_back(context.matrix_letter(matrix_stack.back(), static_cast<unsigned char>(word[i])));
            item.second = context.trace(matrix_stack.back());
            previous = word;
        }
        const auto columns = checked_product({std::size_t(points), context.masks[degree].size()});
        checked_product({std::size_t(word_count), columns, sizeof(Integer)});
        std::vector<std::string> previous_word;
        std::vector<Polynomial> scalar_stack;
        for (int index = 0; index < word_count; ++index) {
            const auto& word = words[index];
            std::size_t common = 0;
            while (common < std::min(word.size(), previous_word.size()) && word[common] == previous_word[common]) ++common;
            scalar_stack.resize(common);
            if (scalar_stack.empty()) { scalar_stack.push_back(traces.at(word[0])); common = 1; }
            for (std::size_t i = common; i < word.size(); ++i)
                scalar_stack.push_back(context.scalar_product(scalar_stack.back(), traces.at(word[i])));
            const auto& result = scalar_stack.back();
            if (result.degree != degree || result.values.size() != columns) throw std::runtime_error("output shape mismatch");
            std::memcpy(output + std::size_t(index) * columns, result.values.data(), columns * sizeof(Integer));
            previous_word = word;
        }
        last_error.clear();
        return 0;
    } catch (const std::exception& error) {
        last_error = error.what();
        return -1;
    }
}
