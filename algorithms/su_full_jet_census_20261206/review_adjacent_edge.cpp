// Check one classical differential at a fresh prime, one target skeleton at a time.
#define main archived_engine_main
#include "engine.cpp"
#undef main

#include <iostream>

struct PivotRow {
    bool occupied = false;
    std::vector<std::pair<size_t, u32>> tail;
};

static bool insert_row(std::vector<u32>& row, std::vector<PivotRow>& pivots) {
    for (size_t j = 0; j < row.size(); ++j) {
        const u64 value = row[j];
        if (!value) continue;
        auto& pivot = pivots[j];
        if (pivot.occupied) {
            for (const auto& [k, coefficient] : pivot.tail)
                row[k] = static_cast<u32>(red(row[k] + (P - value) * coefficient));
            continue;  // Column j is eliminated and will never be read again.
        }
        const u64 inverse = invm(value);
        pivot.occupied = true;
        for (size_t k = j + 1; k < row.size(); ++k)
            if (row[k]) pivot.tail.emplace_back(k, static_cast<u32>(mulm(row[k], inverse)));
        return true;
    }
    return false;
}

int main(int argc, char** argv) {
    if (argc != 10 || !parse_gauge(argv[1])) return 1;
    int weight[5];
    for (int i = 0; i < 5; ++i) weight[i] = std::stoi(argv[i + 2]);
    if (weight[0] < weight[1] || weight[1] < weight[2] || weight[2] < 0 ||
        weight[3] < weight[4] || weight[4] < 0) return 1;
    const int length = std::stoi(argv[7]);
    P = std::stoull(argv[8]);
    const u64 seed = std::stoull(argv[9]);
    if (P != 1000033 || !seed) return 1;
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
        // q0_rows evaluates the source generators on the target probes.
        Probes().swap(skeleton.pr);
        source.dim += skeleton.gens.size();
        source.sk.push_back(std::move(skeleton));
    }

    size_t target_dimension = 0, rank = 0;
    std::vector<PivotRow> pivots(source.dim);
    if (length < sector.Ymax) {
        for (const auto& [key, dimension] : hw_by_skel(sector, length + 1)) {
            Lev target;
            target.Y = length + 1;
            target.sk.push_back(parse_skel(key, length + 1, dimension));
            Skel& skeleton = target.sk.front();
            build_skel_basis(sector, skeleton);
            target.dim = skeleton.piv.size();
            if (target.dim != static_cast<size_t>(dimension)) return 2;
            target_dimension += target.dim;
            auto rows = q0_rows(sector, source, target);
            if (rows.size() != target.dim) return 2;
            for (auto& row : rows) rank += insert_row(row, pivots);
        }
    }
    print_head("rotation_edge_rank", weight, sector, seed);
    std::cout << ",\"length\":" << length << ",\"source\":" << source.dim
              << ",\"target\":" << target_dimension << ",\"rank\":" << rank << "}\n";
}
