// Build one finite-colour minor, releasing probes as soon as their rows are evaluated.
#define N4_PARITY_HELPERS_ONLY
#include "unitary_parity.cpp"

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
    Mtx matrix;
    if (length < sector.Ymax) {
        for (const auto& [key, dimension] : hw_by_skel(sector, length + 1)) {
            Lev target;
            target.Y = length + 1;
            target.sk.push_back(parse_skel(key, length + 1, dimension));
            build_skel_basis(sector, target.sk.front());
            target.dim = target.sk.front().piv.size();
            if (target.dim != static_cast<size_t>(dimension)) return 2;
            Mtx rows = q0_rows(sector, source, target);
            if (rows.size() != target.dim) return 2;
            for (auto& row : rows) matrix.push_back(std::move(row));
        }
    }
    print_head("adjacent_edge_minor", weight, sector, seed);
    std::cout << ",\"length\":" << length << ",\"source\":" << source.dim
              << ",\"target\":" << matrix.size() << ",\"minor\":";
    print_minor(std::move(matrix), source.dim, true);
    std::cout << "}\n";
}
