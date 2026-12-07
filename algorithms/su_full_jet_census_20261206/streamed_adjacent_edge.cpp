// Evaluate and eliminate consecutive target rows without storing the original matrix.
#define N4_PARITY_HELPERS_ONLY
#include "unitary_parity.cpp"

struct Tail {
    bool occupied = false;
    std::vector<u32> dense;
    std::vector<std::pair<int, u32>> sparse;
};

class RowProfile {
    std::vector<Tail> pivots;
    std::vector<std::int64_t> row;
    std::vector<size_t> rows, columns;
    u64 determinant = 1;

public:
    explicit RowProfile(size_t width) : pivots(width), row(width) {}

    void insert(const std::vector<u32>& input, size_t number) {
        std::copy(input.begin(), input.end(), row.begin());
        for (size_t i = 0; i < row.size(); ++i) {
            if (!row[i]) continue;
            std::int64_t value = row[i] % static_cast<std::int64_t>(P);
            if (value < 0) value += P;
            if (!value) continue;
            auto& pivot = pivots[i];
            if (pivot.occupied) {
                for (size_t j = 0; j < pivot.dense.size(); ++j)
                    row[i+1+j] -= value * pivot.dense[j];
                for (const auto& [j, entry] : pivot.sparse)
                    row[j] -= value * entry;
                continue;
            }
            pivot.occupied = true;
            const u64 inverse = invm(value);
            size_t nonzero = 0;
            for (size_t j = i+1; j < row.size(); ++j) {
                auto reduced = row[j] % static_cast<std::int64_t>(P);
                if (reduced < 0) reduced += P;
                row[j] = mulm(reduced, inverse);
                nonzero += row[j] != 0;
            }
            const size_t width = row.size()-i-1;
            if (nonzero*sizeof(std::pair<int, u32>) >= width*sizeof(u32)) {
                pivot.dense.assign(row.begin()+i+1, row.end());
            } else {
                pivot.sparse.reserve(nonzero);
                for (size_t j = i+1; j < row.size(); ++j)
                    if (row[j]) pivot.sparse.emplace_back(j, row[j]);
            }
            const auto inversions = std::count_if(columns.begin(), columns.end(),
                                                   [i](size_t j) { return j > i; });
            if (inversions % 2) determinant = P - determinant;
            determinant = mulm(determinant, value);
            rows.push_back(number);
            columns.push_back(i);
            return;
        }
    }

    void print() {
        std::sort(columns.begin(), columns.end());
        std::cout << "{\"rank\":" << rows.size() << ",\"det\":" << determinant << ",\"rows\":";
        print_indices(rows);
        std::cout << ",\"columns\":";
        print_indices(columns);
        std::cout << "}";
    }
};

int main(int argc, char** argv) {
    if (argc != 10 || !parse_gauge(argv[1])) return 1;
    int weight[5];
    for (int i = 0; i < 5; ++i) weight[i] = std::stoi(argv[i+2]);
    if (weight[0] < weight[1] || weight[1] < weight[2] || weight[2] < 0 ||
        weight[3] < weight[4] || weight[4] < 0) return 1;
    const int length = std::stoi(argv[7]);
    P = std::stoull(argv[8]);
    const u64 seed = std::stoull(argv[9]);
    if (P != 1000003 || !seed) return 1;
    RS = seed;
    MERS = false;
    HWCHECK = true;
    VERB = 0;
    NTHREADS = 1;
    set_mm();
    set_bmm();
    const Sector sector = make_sector(weight);
    if (length < 1 || length > sector.Ymax) return 1;
    init_all({sector});

    Lev source;
    source.Y = length;
    for (const auto& [key, dimension] : hw_by_skel(sector, length)) {
        auto skeleton = parse_skel(key, length, dimension);
        build_skel_basis(sector, skeleton);
        if (skeleton.gens.size() != static_cast<size_t>(dimension)) return 2;
        Probes().swap(skeleton.pr);
        source.dim += skeleton.gens.size();
        source.sk.push_back(std::move(skeleton));
    }
    // At most one subtraction of size < P^2 per pivot in a delayed residue.
    if (source.dim > 8000000) return 2;
    RowProfile profile(source.dim);
    size_t height = 0;
    if (length < sector.Ymax) {
        for (const auto& [key, dimension] : hw_by_skel(sector, length+1)) {
            Lev target;
            target.Y = length+1;
            target.sk.push_back(parse_skel(key, target.Y, dimension));
            auto& skeleton = target.sk.front();
            for (i64 start = 0; start < dimension; start += 32) {
                const int count = static_cast<int>(std::min<i64>(32, dimension-start));
                skeleton.pr.clear();
                add_probes(skeleton, skeleton.pr, count, false);
                skeleton.piv.resize(count);
                std::iota(skeleton.piv.begin(), skeleton.piv.end(), 0);
                target.dim = count;
                const auto batch = q0_rows(sector, source, target);
                if (batch.size() != target.dim) return 2;
                for (const auto& evaluated : batch) {
                    if (evaluated.size() != source.dim) return 2;
                    profile.insert(evaluated, height++);
                }
            }
        }
    }
    print_head("adjacent_edge_minor", weight, sector, seed);
    std::cout << ",\"length\":" << length << ",\"source\":" << source.dim
              << ",\"target\":" << height << ",\"minor\":";
    profile.print();
    std::cout << "}\n";
}
