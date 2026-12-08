// Evaluate Q0 on complete source frames and sparse batches of target functionals.
#define N4_PARITY_HELPERS_ONLY
#include "unitary_parity.cpp"
#include <climits>

extern "C" int sparse_minor(int, int, int, const int*, const int*, const int*, int*, int*, int*);

int main(int argc, char** argv) {
    if (argc != 10 || !parse_gauge(argv[1])) return 1;
    int weight[5];
    for (int i = 0; i < 5; ++i) weight[i] = std::stoi(argv[i + 2]);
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
        Skel skeleton = parse_skel(key, length, dimension);
        build_skel_basis(sector, skeleton);
        if (skeleton.gens.size() != static_cast<size_t>(dimension)) return 2;
        Probes().swap(skeleton.pr);
        source.dim += skeleton.gens.size();
        source.sk.push_back(std::move(skeleton));
    }
    if (source.dim > INT_MAX) return 2;

    // Physical target rows become the columns of the transposed sparse matrix.
    std::vector<int> offsets{0}, indices, entries;
    if (length < sector.Ymax) {
        for (const auto& [key, dimension] : hw_by_skel(sector, length + 1)) {
            Lev target;
            target.Y = length + 1;
            target.sk.push_back(parse_skel(key, target.Y, dimension));
            Skel& target_skeleton = target.sk.front();
            for (i64 start = 0; start < dimension; start += 32) {
                const int count = static_cast<int>(std::min<i64>(32, dimension - start));
                target_skeleton.pr.clear();
                add_probes(target_skeleton, target_skeleton.pr, count, false);
                target_skeleton.piv.resize(count);
                std::iota(target_skeleton.piv.begin(), target_skeleton.piv.end(), 0);
                target.dim = count;
                const auto rows = q0_rows(sector, source, target);
                if (rows.size() != target.dim) return 2;
                for (const auto& row : rows) {
                    for (size_t i = 0; i < row.size(); ++i) {
                        if (!row[i]) continue;
                        indices.push_back(static_cast<int>(i));
                        entries.push_back(static_cast<int>(row[i]));
                    }
                    if (entries.size() > INT_MAX || offsets.size() > INT_MAX) return 2;
                    offsets.push_back(static_cast<int>(entries.size()));
                }
            }
        }
    }

    const int height = static_cast<int>(offsets.size() - 1);
    const int bound = std::min(height, static_cast<int>(source.dim));
    std::vector<int> columns(bound), rows(bound);
    int determinant = 1;
    const int rank = sparse_minor(static_cast<int>(source.dim), height, static_cast<int>(entries.size()),
                                  offsets.data(), indices.data(), entries.data(), columns.data(),
                                  rows.data(), &determinant);
    if (rank < 0 || !determinant) return 3;
    print_head("adjacent_edge_minor", weight, sector, seed);
    std::cout << ",\"length\":" << length << ",\"source\":" << source.dim << ",\"target\":" << height
              << ",\"minor\":{\"rank\":" << rank << ",\"det\":" << determinant << ",\"rows\":";
    print_indices(std::vector<size_t>(rows.begin(), rows.begin() + rank));
    std::cout << ",\"columns\":";
    print_indices(std::vector<size_t>(columns.begin(), columns.begin() + rank));
    std::cout << "}}\n";
}
