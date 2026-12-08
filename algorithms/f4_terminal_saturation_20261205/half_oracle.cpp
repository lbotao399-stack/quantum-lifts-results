// Expose the pinned integer epsilon contractions for an independent six-cubic replay.
#include "../f4_tensor_independent_20261205/integer_reverse_right.cpp"

namespace {
Oracle::Matrices read_matrices(const std::uint32_t* entries) {
    Oracle::Matrices matrices;
    for (std::size_t i = 0; i < matrices.size(); ++i) {
        const auto* start = entries + i * 676;
        matrices[i].assign(start, start + 676);
    }
    return matrices;
}
}

extern "C" int half_value(std::uint32_t prime, const std::uint32_t* corner,
        const std::uint32_t* entries, const int* pattern,
        std::uint32_t* intermediate, std::uint32_t* result) {
    try {
        Oracle oracle(prime);
        auto matrices = read_matrices(entries);
        Vector full_corner(corner, corner + oracle.fourth);
        auto end = oracle.epsilon4(full_corner, matrices, pattern);
        auto value = oracle.epsilon3(end, matrices, pattern + 3);
        std::copy(end.begin(), end.end(), intermediate);
        std::copy(value.begin(), value.end(), result);
        return 0;
    } catch (const std::exception& e) { error_text = e.what(); return 1; }
}

extern "C" int half_pullback(std::uint32_t prime, const std::uint32_t* corner,
        const std::uint32_t* entries, const int* pattern, const std::uint32_t* intermediate,
        const std::uint32_t* seed, std::uint32_t* result) {
    try {
        Oracle oracle(prime);
        auto matrices = read_matrices(entries);
        auto size = oracle.fourth;
        auto derivative = oracle.half_derivative(Vector(corner, corner + size),
            Vector(intermediate, intermediate + size), matrices, pattern, Vector(seed, seed + size));
        for (std::size_t i = 0; i < derivative.size(); ++i) {
            std::copy(derivative[i].begin(), derivative[i].end(), result + i * 676);
        }
        return 0;
    } catch (const std::exception& e) { error_text = e.what(); return 1; }
}
