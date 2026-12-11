// Exact odd trace coefficients by colour-edge permutations.
// Unlike the historical checker, no table indexed by all length! permutations is built.
#include <algorithm>
#include <array>
#include <cstdint>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
constexpr int maximum_length = 30;
using Slots = std::array<int, maximum_length>;

struct Frame {
    int colours, length, count;
    Slots labels{};
    std::map<std::string, std::pair<int, std::int64_t>> words;

    static int parity(const std::vector<int>& order) {
        int sign = 1;
        for (std::size_t i = 0; i < order.size(); ++i)
            for (std::size_t j = i + 1; j < order.size(); ++j)
                if (order[i] > order[j]) sign = -sign;
        return sign;
    }

    static std::int64_t symmetries(const std::vector<std::vector<int>>& traces) {
        std::int64_t multiplicity = 1;
        std::map<std::vector<int>, int> copies;
        for (const auto& trace : traces) {
            int rotations = 0;
            for (int shift = 0; shift < int(trace.size()); ++shift) {
                bool equal = true;
                for (int j = 0; j < int(trace.size()); ++j)
                    equal = equal && trace[j] == trace[(j + shift) % trace.size()];
                if (equal) {
                    if ((shift * (trace.size() - 1)) % 2)
                        throw std::invalid_argument("a cyclically zero trace was supplied");
                    ++rotations;
                }
            }
            multiplicity *= rotations;
            int copies_now = ++copies[trace];
            if (copies_now > 1 && trace.size() % 2)
                throw std::invalid_argument("a repeated odd trace was supplied");
            multiplicity *= copies_now;
        }
        return multiplicity;
    }

    Frame(int n, int y, int number, const std::uint8_t* types,
          const std::uint8_t* encoded)
        : colours(n), length(y), count(number) {
        if (n < 3 || n > 65535 || y < 2 || y > maximum_length || number <= 0)
            throw std::invalid_argument("unsupported trace frame");
        for (int j = 0; j < y; ++j) {
            if (types[j] >= y) throw std::invalid_argument("invalid letter label");
            labels[j] = types[j];
        }
        for (int index = 0; index < number; ++index) {
            const auto* row = encoded + index * y;
            std::vector<std::vector<int>> traces;
            std::vector<int> trace;
            std::array<int, maximum_length> used{}, supplied{};
            for (int j = 0; j < y; ++j) {
                ++supplied[labels[j]];
                if ((row[j] >> 1) >= y) throw std::invalid_argument("invalid word label");
                ++used[row[j] >> 1];
                trace.push_back(row[j] >> 1);
                if (row[j] & 1) {
                    if (trace.size() < 2) throw std::invalid_argument("length-one trace");
                    traces.push_back(trace);
                    trace.clear();
                }
            }
            if (!trace.empty() || supplied != used)
                throw std::invalid_argument("incomplete trace content");
            const std::string key(reinterpret_cast<const char*>(row), y);
            if (!words.emplace(key, std::make_pair(index, symmetries(traces))).second)
                throw std::invalid_argument("duplicate trace word");
        }
    }

    // Return the canonical trace word and its exact exterior sign. The slots
    // are the fixed independent Grassmann coordinates of the monomial.
    std::pair<std::string, int> canonical(const Slots& permutation) const {
        unsigned used = 0;
        std::vector<std::vector<int>> traces;
        std::vector<int> slot_order;
        int sign = 1;
        for (int first = 0; first < length; ++first) {
            if (used & (1u << first)) continue;
            std::vector<int> trace;
            int current = first;
            do {
                if (used & (1u << current)) throw std::logic_error("invalid permutation");
                used |= 1u << current;
                slot_order.push_back(current);
                trace.push_back(labels[current]);
                current = permutation[current];
            } while (current != first);
            if (trace.size() == 1) return {std::string(), 0};
            std::vector<int> best = trace;
            int best_sign = 1;
            for (int shift = 1; shift < int(trace.size()); ++shift) {
                std::vector<int> rotated;
                for (int j = 0; j < int(trace.size()); ++j)
                    rotated.push_back(trace[(j + shift) % trace.size()]);
                int rotation_sign = (shift * (trace.size() - 1)) % 2 ? -1 : 1;
                if (rotated < best) {
                    best = std::move(rotated);
                    best_sign = rotation_sign;
                } else if (rotated == best && rotation_sign != best_sign) {
                    return {std::string(), 0};
                }
            }
            sign *= best_sign;
            traces.push_back(std::move(best));
        }
        sign *= parity(slot_order);
        // The native multitrace ordering is lexicographic in the letters.
        const auto less = [](const auto& a, const auto& b) {
            return a < b;
        };
        for (std::size_t i = 0; i < traces.size(); ++i)
            for (std::size_t j = i + 1; j < traces.size(); ++j) {
                if (traces[i] == traces[j] && traces[i].size() % 2)
                    return {std::string(), 0};
                if (less(traces[j], traces[i]) && traces[i].size() % 2 && traces[j].size() % 2)
                    sign = -sign;
            }
        std::sort(traces.begin(), traces.end(), less);
        std::string key;
        key.reserve(length);
        for (const auto& trace : traces)
            for (std::size_t j = 0; j < trace.size(); ++j)
                key.push_back(char((trace[j] << 1) | int(j + 1 == trace.size())));
        return {key, sign};
    }

    void evaluate(const std::uint32_t* sites, std::int64_t* values) const {
        std::fill(values, values + count, 0);
        Slots starts{}, ends{}, permutation{};
        auto expand = [&](auto&& self, int slot, int sign) -> void {
            if (slot < length) {
                starts[slot] = sites[slot] / colours;
                ends[slot] = sites[slot] % colours;
                self(self, slot + 1, sign);
                if (starts[slot] == ends[slot]) {
                    starts[slot] = ends[slot] = colours - 1;
                    self(self, slot + 1, -sign);
                }
                return;
            }
            std::vector<unsigned> by_start(colours, 0);
            std::vector<int> balance(colours, 0);
            for (int j = 0; j < length; ++j) {
                by_start[starts[j]] |= 1u << j;
                ++balance[starts[j]];
                --balance[ends[j]];
            }
            for (int j = 0; j < colours; ++j) if (balance[j]) return;
            auto join = [&](auto&& visit, int slot, unsigned used) -> void {
                if (slot == length) {
                    auto [word, exterior_sign] = canonical(permutation);
                    if (!exterior_sign) return;
                    auto found = words.find(word);
                    if (found != words.end())
                        values[found->second.first] += sign * exterior_sign * found->second.second;
                    return;
                }
                unsigned choices = by_start[ends[slot]] & ~used & ~(1u << slot);
                while (choices) {
                    unsigned bit = choices & -choices;
                    choices -= bit;
                    permutation[slot] = __builtin_ctz(bit);
                    visit(visit, slot + 1, used | bit);
                }
            };
            join(join, 0, 0);
        };
        expand(expand, 0, 1);
    }
};
}

extern "C" void* pure_frame(int n, int y, int words, const std::uint8_t* labels,
                            const std::uint8_t* traces) {
    try { return new Frame(n, y, words, labels, traces); }
    catch (...) { return nullptr; }
}
extern "C" int pure_rows(const void* handle, int number, const std::uint32_t* sites,
                          std::int64_t* result) {
    if (!handle || number < 0) return 1;
    const auto& frame = *static_cast<const Frame*>(handle);
    for (int row = 0; row < number; ++row) {
        const auto* coordinates = sites + row * frame.length;
        for (int j = 0; j < frame.length; ++j) {
            if (coordinates[j] >= std::uint64_t(frame.colours) * frame.colours - 1) return 2;
            if (j && frame.labels[j] == frame.labels[j-1] && coordinates[j] <= coordinates[j-1]) return 3;
        }
        frame.evaluate(coordinates, result + row * frame.count);
    }
    return 0;
}
extern "C" void pure_release(void* handle) { delete static_cast<Frame*>(handle); }
