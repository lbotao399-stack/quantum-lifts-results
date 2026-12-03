// Independent literal G2 matrix/exterior evaluator for already-expanded words.
// This file contains no Q0 rule, flavour projector, production kernel, or rank
// routine. Q0 and projection are expanded symbolically in Python before use.
#include <algorithm>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
constexpr std::int64_t prime = 1000003;
constexpr int colour = 7;
thread_local std::string last_error;

struct Value {
    int degree = 0;
    std::vector<std::int64_t> entries;
};

void combinations(int k, int count, int next, int mask, std::vector<int>& result) {
    if (count == 0) { result.push_back(mask); return; }
    for (int j = next; j <= k-count; ++j)
        combinations(k, count-1, j+1, mask|(1<<j), result);
}

std::int64_t residue(std::int64_t value) {
    value %= prime;
    return value < 0 ? value+prime : value;
}
}

extern "C" const char* independent_trace_error() { return last_error.c_str(); }

extern "C" int independent_trace_values(
    int points, int k, int words,
    const std::int64_t* letter_offsets, const std::int64_t* letters,
    const std::int64_t* word_offsets, const std::uint8_t* encoded_words,
    const std::int64_t* output_offsets, std::int64_t* output) {
    try {
        if (points < 1 || k < 0 || k > 12 || words < 0)
            throw std::runtime_error("invalid frame dimensions");
        // Even products sum seven products. Odd exterior products sum at most
        // k such matrix products with signs. Final traces sum k*49 products.
        // All these sums fit signed 64-bit exactly.
        static_assert(12LL*49*(prime-1)*(prime-1) < INT64_MAX);
        std::vector<std::vector<int>> masks(k+1), indices(k+1);
        for (int d = 0; d <= k; ++d) {
            combinations(k,d,0,0,masks[d]);
            indices[d].assign(1<<k,-1);
            for (int index=0; index<(int)masks[d].size(); ++index)
                indices[d][masks[d][index]]=index;
        }
        std::vector<Value> stack;
        std::vector<std::uint8_t> previous;
        for (int word_index=0; word_index<words; ++word_index) {
            auto start=word_offsets[word_index], end=word_offsets[word_index+1];
            if (end-start < 2) throw std::runtime_error("necklace must have at least two letters");
            std::vector<std::uint8_t> word(encoded_words+start,encoded_words+end);
            int common=0;
            while (common<(int)word.size() && common<(int)previous.size()
                   && word[common]==previous[common]) ++common;
            common=std::min(common,(int)stack.size());
            stack.resize(common);
            if (stack.empty()) {
                int letter=word[0];
                if (letter>6) throw std::runtime_error("unknown letter");
                int odd=letter>=3 && letter<=5;
                int components=odd?k:1;
                Value first;
                first.degree=odd;
                auto number=(std::size_t)points*components*colour*colour;
                first.entries.assign(letters+letter_offsets[letter],letters+letter_offsets[letter]+number);
                stack.push_back(std::move(first));
            }
            for (int position=(int)stack.size(); position<(int)word.size()-1; ++position) {
                int letter=word[position];
                if (letter>6) throw std::runtime_error("unknown letter");
                int odd=letter>=3 && letter<=5;
                const Value& left=stack.back();
                const auto* right=letters+letter_offsets[letter];
                int degree=left.degree+odd;
                if (degree>k) throw std::runtime_error("exterior degree exceeds frame");
                int left_components=(int)masks[left.degree].size();
                int components=(int)masks[degree].size();
                Value next;
                next.degree=degree;
                next.entries.resize((std::size_t)points*components*colour*colour);
                for (int point=0; point<points; ++point) {
                    for (int component=0; component<components; ++component) {
                        auto* result=next.entries.data()+((std::size_t)point*components+component)*49;
                        if (!odd) {
                            const auto* a=left.entries.data()+((std::size_t)point*left_components+component)*49;
                            const auto* b=right+(std::size_t)point*49;
                            for (int row=0; row<7; ++row) for (int column=0; column<7; ++column) {
                                std::int64_t total=0;
                                for (int inner=0; inner<7; ++inner)
                                    total+=a[row*7+inner]*b[inner*7+column];
                                result[row*7+column]=residue(total);
                            }
                        } else {
                            int mask=masks[degree][component];
                            for (int row=0; row<7; ++row) for (int column=0; column<7; ++column) {
                                std::int64_t total=0;
                                for (int generator=0; generator<k; ++generator) {
                                    if (!(mask&(1<<generator))) continue;
                                    int left_component=indices[left.degree][mask^(1<<generator)];
                                    const auto* a=left.entries.data()+((std::size_t)point*left_components+left_component)*49;
                                    const auto* b=right+((std::size_t)point*k+generator)*49;
                                    std::int64_t term=0;
                                    for (int inner=0; inner<7; ++inner)
                                        term+=a[row*7+inner]*b[inner*7+column];
                                    total+=(__builtin_popcount((unsigned)mask>>(generator+1))&1)?-term:term;
                                }
                                result[row*7+column]=residue(total);
                            }
                        }
                    }
                }
                stack.push_back(std::move(next));
            }
            const Value& value=stack.back();
            int letter=word.back();
            int odd=letter>=3 && letter<=5;
            int degree=value.degree+odd;
            if (degree>k) throw std::runtime_error("exterior degree exceeds frame");
            int components=(int)masks[degree].size();
            int left_components=(int)masks[value.degree].size();
            const auto* right=letters+letter_offsets[letter];
            auto count=(std::size_t)points*components;
            if ((std::size_t)(output_offsets[word_index+1]-output_offsets[word_index])!=count)
                throw std::runtime_error("output layout mismatch");
            for (int point=0; point<points; ++point) for (int component=0; component<components; ++component) {
                std::int64_t total=0;
                if (!odd) {
                    const auto* a=value.entries.data()+((std::size_t)point*left_components+component)*49;
                    const auto* b=right+(std::size_t)point*49;
                    for (int row=0; row<7; ++row) for (int inner=0; inner<7; ++inner)
                        total+=a[row*7+inner]*b[inner*7+row];
                } else {
                    int mask=masks[degree][component];
                    for (int generator=0; generator<k; ++generator) {
                        if (!(mask&(1<<generator))) continue;
                        int left_component=indices[value.degree][mask^(1<<generator)];
                        const auto* a=value.entries.data()+((std::size_t)point*left_components+left_component)*49;
                        const auto* b=right+((std::size_t)point*k+generator)*49;
                        std::int64_t term=0;
                        for (int row=0; row<7; ++row) for (int inner=0; inner<7; ++inner)
                            term+=a[row*7+inner]*b[inner*7+row];
                        total+=(__builtin_popcount((unsigned)mask>>(generator+1))&1)?-term:term;
                    }
                }
                output[output_offsets[word_index]+(std::size_t)point*components+component]=residue(total);
            }
            previous=std::move(word);
        }
        return 0;
    } catch (const std::exception& error) {
        last_error=error.what();
        return 1;
    }
}
