// Exact DressedRelation.mul for the fixed empty-core determinant-five source.
// Python supplies integer coefficients after clearing one common denominator
// in each input polynomial, then restores the product of those denominators.
#include <algorithm>
#include <cstdint>
#include <exception>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace {
using I = std::int64_t;
using U = std::uint64_t;
using Wide = __int128;
struct Row { U mask, weight, bulk, low; I high; };
static_assert(sizeof(Row) == 40, "The Python and native row layouts must agree");
struct Context { std::unordered_set<U> divisors; std::vector<Row> result; };
using Polynomial = std::unordered_map<U, Wide>;
thread_local std::string error;

Wide value(const Row& row) {
    return static_cast<Wide>(row.high) * (Wide(1) << 64) + row.low;
}
Wide multiply(Wide left, Wide right) {
    Wide result;
    if (__builtin_mul_overflow(left, right, &result))
        throw std::overflow_error("Exact convolution product exceeds signed 128 bits; no result accepted");
    return result;
}
Wide negate(Wide input) {
    Wide result;
    if (__builtin_sub_overflow(Wide(0), input, &result))
        throw std::overflow_error("Exact convolution sign exceeds signed 128 bits; no result accepted");
    return result;
}
void add(Polynomial& polynomial, U key, Wide input) {
    auto found = polynomial.find(key);
    if (found == polynomial.end()) {
        if (input) polynomial.emplace(key, input);
    } else {
        Wide result;
        if (__builtin_add_overflow(found->second, input, &result))
            throw std::overflow_error("Exact convolution sum exceeds signed 128 bits; no result accepted");
        if (result) found->second = result;
        else polynomial.erase(found);
    }
}
bool negative_exterior(U left, U right) {
    unsigned exponent = 0;
    while (right) {
        unsigned bit = __builtin_ctzll(right);
        right &= right - 1;
        exponent += __builtin_popcountll(left >> (bit + 1));
    }
    return exponent % 2;
}
void validate(const Row& row, const Context& context) {
    if (row.mask >= 64 || row.bulk > 2 || !context.divisors.count(row.weight))
        throw std::invalid_argument("Input lies outside the fixed native source polynomial domain");
}
}

extern "C" const char* so19_convolution_error() { return error.c_str(); }

extern "C" void* so19_convolution_create(U count, const U* divisors) {
    Context* context = nullptr;
    try {
        context = new Context;
        for (U index = 0; index < count; ++index) {
            U weight = divisors[index];
            if (weight >= (U(1) << 27)) throw std::invalid_argument("Scalar code exceeds twenty-seven bits");
            for (unsigned bit = 0; bit < 27; bit += 3)
                if (((weight >> bit) & 7) > 5) throw std::invalid_argument("Scalar exponent exceeds the declared five");
            context->divisors.insert(weight);
        }
        if (!context->divisors.count(0)) throw std::invalid_argument("Zero scalar divisor is required");
        error.clear();
        return context;
    } catch (const std::exception& exception) {
        delete context;
        error = exception.what();
        return nullptr;
    }
}

extern "C" void so19_convolution_destroy(void* pointer) { delete static_cast<Context*>(pointer); }

extern "C" int so19_convolution_evaluate(void* pointer, U left_count, const Row* left,
                                          U right_count, const Row* right,
                                          const Row** output, U* count) {
    try {
        if (!pointer) throw std::invalid_argument("Missing native source context");
        auto& context = *static_cast<Context*>(pointer);
        for (U index = 0; index < left_count; ++index) validate(left[index], context);
        for (U index = 0; index < right_count; ++index) validate(right[index], context);
        Polynomial result;
        for (U i = 0; i < left_count; ++i) {
            Wide coefficient = value(left[i]);
            if (!coefficient) continue;
            for (U j = 0; j < right_count; ++j) {
                if ((left[i].mask & right[j].mask) || left[i].bulk + right[j].bulk > 2) continue;
                // Add the complete scalar codes before exact membership.
                // Never discard or mask a carry before this lookup.
                U weight = left[i].weight + right[j].weight;
                if (!context.divisors.count(weight)) continue;
                Wide contribution = multiply(coefficient, value(right[j]));
                if (negative_exterior(left[i].mask, right[j].mask)) contribution = negate(contribution);
                U key = (weight << 8) | ((left[i].mask | right[j].mask) << 2) |
                        (left[i].bulk + right[j].bulk);
                add(result, key, contribution);
            }
        }
        context.result.clear();
        for (const auto& item : result) {
            U low = static_cast<U>(item.second);
            I high = static_cast<I>((item.second - static_cast<Wide>(low)) / (Wide(1) << 64));
            context.result.push_back({(item.first >> 2) & 63, item.first >> 8,
                                      item.first & 3, low, high});
        }
        std::sort(context.result.begin(), context.result.end(), [](const Row& left, const Row& right) {
            if (left.mask != right.mask) return left.mask < right.mask;
            if (left.weight != right.weight) return left.weight < right.weight;
            return left.bulk < right.bulk;
        });
        *output = context.result.data();
        *count = context.result.size();
        error.clear();
        return 0;
    } catch (const std::exception& exception) {
        error = exception.what();
        *output = nullptr;
        *count = 0;
        return -1;
    }
}
