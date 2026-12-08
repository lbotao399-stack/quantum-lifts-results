// Fresh complete source and target frames, reduced in reverse column order.
#include <iostream>
#define main archived_engine_main
#include "engine.cpp"
#undef main

struct CompactPivot {
    bool used = false;
    std::vector<u32> values;
    std::vector<u32> positions;
};

static bool independent(const std::vector<u32>& input, std::vector<CompactPivot>& pivots) {
    // Each coordinate receives at most input.size() subtractions smaller than P^2.
    std::vector<std::int64_t> row(input.begin(), input.end());
    for (size_t j = row.size(); j-- > 0;) {
        if (!row[j]) continue;
        auto coefficient = row[j] % static_cast<std::int64_t>(P);
        if (coefficient < 0) coefficient += P;
        if (!coefficient) continue;
        auto& pivot = pivots[j];
        if (pivot.used) {
            if (pivot.positions.empty()) {
                for (size_t k = 0; k < pivot.values.size(); ++k)
                    row[k] -= coefficient * pivot.values[k];
            } else {
                for (size_t k = 0; k < pivot.values.size(); ++k)
                    row[pivot.positions[k]] -= coefficient * pivot.values[k];
            }
            continue;
        }
        pivot.used = true;
        const auto scale = invm(coefficient);
        size_t support = 0;
        for (size_t k = 0; k < j; ++k) {
            auto residue = row[k] % static_cast<std::int64_t>(P);
            if (residue < 0) residue += P;
            row[k] = mulm(residue,scale);
            support += row[k] != 0;
        }
        if (2*support >= j) {
            pivot.values.assign(row.begin(),row.begin()+j);
        } else {
            pivot.positions.reserve(support);
            pivot.values.reserve(support);
            for (size_t k = 0; k < j; ++k) if (row[k]) {
                pivot.positions.push_back(static_cast<u32>(k));
                pivot.values.push_back(static_cast<u32>(row[k]));
            }
        }
        return true;
    }
    return false;
}

int main(int argc, char** argv) {
    if (argc != 10 || !parse_gauge(argv[1])) return 1;
    int weight[5];
    for (int i = 0; i < 5; ++i) weight[i] = std::stoi(argv[i+2]);
    if (weight[0]<weight[1] || weight[1]<weight[2] || weight[2]<0 ||
        weight[3]<weight[4] || weight[4]<0) return 1;
    const int length = std::stoi(argv[7]);
    P = std::stoull(argv[8]);
    const auto seed = std::stoull(argv[9]);
    if (P != 1000033 || !seed) return 1;
    RS = seed;
    MERS = false;
    HWCHECK = true;
    VERB = 0;
    NTHREADS = 1;
    set_mm();
    set_bmm();
    const Sector sector = make_sector(weight);
    if (length<1 || length>sector.Ymax) return 1;
    init_all({sector});
    Lev source;
    source.Y = length;
    for (const auto& [key, dimension] : hw_by_skel(sector,length)) {
        auto skeleton = parse_skel(key,length,dimension);
        build_skel_basis(sector,skeleton);
        if (skeleton.gens.size() != static_cast<size_t>(dimension)) return 2;
        Probes().swap(skeleton.pr);
        source.dim += skeleton.gens.size();
        source.sk.push_back(std::move(skeleton));
    }
    if (source.dim > 8000000) return 2;
    size_t height = 0, rank = 0;
    std::vector<CompactPivot> pivots(source.dim);
    if (length < sector.Ymax) {
        for (const auto& [key, dimension] : hw_by_skel(sector,length+1)) {
            Lev target;
            target.Y = length+1;
            target.sk.push_back(parse_skel(key,target.Y,dimension));
            auto& skeleton = target.sk.front();
            build_skel_basis(sector,skeleton);
            auto coordinates = std::move(skeleton.piv);
            if (coordinates.size() != static_cast<size_t>(dimension)) return 2;
            for (size_t start = 0; start < coordinates.size(); start += 32) {
                target.dim = std::min<size_t>(32,coordinates.size()-start);
                skeleton.piv.assign(coordinates.begin()+start,coordinates.begin()+start+target.dim);
                const auto batch = q0_rows(sector,source,target);
                if (batch.size() != target.dim) return 2;
                for (const auto& row : batch) {
                    if (row.size() != source.dim) return 2;
                    rank += independent(row,pivots);
                }
                height += batch.size();
            }
        }
    }
    print_head("rotation_edge_rank",weight,sector,seed);
    std::cout << ",\"length\":" << length << ",\"source\":" << source.dim
              << ",\"target\":" << height << ",\"rank\":" << rank << "}\n";
}
