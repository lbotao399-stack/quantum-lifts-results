// Incremental determinant of a streamed product evaluation matrix at the certificate prime.
#include "sparse_minor.cpp"

struct ProductRowSpace {
    explicit ProductRowSpace(int width) : occupied(width), tails(width), row(width) {}
    std::vector<bool> occupied;
    std::vector<std::vector<int>> tails;
    std::vector<std::int64_t> row;
    int determinant = 1;
};

extern "C" void *product_rows_create(int width) {
    if (width < 1 || width > 8000000) return nullptr;
    try { return new ProductRowSpace(width); }
    catch (const std::bad_alloc &) { return nullptr; }
}

extern "C" void product_rows_free(ProductRowSpace *space) { delete space; }

extern "C" int product_rows_insert(ProductRowSpace *space, const int *input, int *determinant) {
    auto &row = space->row;
    std::copy(input, input + row.size(), row.begin());
    try {
        for (size_t i = 0; i < row.size(); ++i) {
            const int coefficient = residue(row[i]);
            if (!coefficient) continue;
            auto &tail = space->tails[i];
            if (space->occupied[i]) {
                for (size_t k = 0; k < tail.size(); ++k)
                    row[i+1+k] -= static_cast<std::int64_t>(coefficient)*tail[k];
                continue;
            }
            tail.resize(row.size()-i-1);
            const int scale = inverse(coefficient);
            for (size_t k = 0; k < tail.size(); ++k)
                tail[k] = residue(static_cast<std::int64_t>(residue(row[i+1+k]))*scale);
            if (std::count(space->occupied.begin()+i+1,space->occupied.end(),true) % 2)
                space->determinant = prime-space->determinant;
            space->determinant = residue(static_cast<std::int64_t>(space->determinant)*coefficient);
            space->occupied[i] = true;
            *determinant = space->determinant;
            return static_cast<int>(i);
        }
        return -1;
    } catch (const std::bad_alloc &) { return -2; }
}
