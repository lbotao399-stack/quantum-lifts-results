// Complete native source coordinates; literal target evaluations and Cartan rows.
// The row eliminator is the public streamed_adjacent_edge.cpp algorithm.
// Every retained determinant is a lower bound on the rational map rank.
#define N4_PARITY_HELPERS_ONLY
#include "unitary_parity.cpp"
#include <fstream>
#include <cstdio>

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
        if (input.size() != row.size()) throw std::runtime_error("row width differs");
        std::copy(input.begin(), input.end(), row.begin());
        for (size_t i = 0; i < row.size(); ++i) {
            if (!row[i]) continue;
            auto value = row[i] % static_cast<std::int64_t>(P);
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

    size_t rank() const { return rows.size(); }

    void print(std::ostream& output = std::cout) const {
        auto sorted_columns = columns;
        std::sort(sorted_columns.begin(), sorted_columns.end());
        const auto indices = [&output](const std::vector<size_t>& values) {
            output << "[";
            for (size_t i = 0; i < values.size(); ++i) {
                if (i) output << ",";
                output << values[i];
            }
            output << "]";
        };
        output << "{\"rank\":" << rows.size() << ",\"det\":" << determinant << ",\"rows\":";
        indices(rows);
        output << ",\"columns\":";
        indices(sorted_columns);
        output << "}";
    }
};

int main(int argc, char** argv) {
    if (argc != 11 || std::string(argv[1]) != "SU3" || !parse_gauge(argv[1])) return 1;
    int weight[5];
    for (int i = 0; i < 5; ++i) weight[i] = std::stoi(argv[i+2]);
    if (weight[0] < weight[1] || weight[1] < weight[2] || weight[2] < 0 ||
        weight[3] < weight[4] || weight[4] < 0) return 1;
    const int length = std::stoi(argv[7]);
    P = std::stoull(argv[8]);
    const u64 seed = std::stoull(argv[9]);
    const std::string mode = argv[10];
    if ((P != 1000003 && P != 1000033) || !seed || (mode != "joint" && mode != "edge")) return 1;
    RS = seed;
    MERS = false;
    HWCHECK = true;
    VERB = 1;
    NTHREADS = 1;
    set_mm();
    set_bmm();
    const Sector sector = make_sector(weight);
    if (length < 1 || length > sector.Ymax) return 1;
    const double started = now();
    init_all({sector});

    Lev source;
    source.Y = length;
    for (const auto& [key, dimension] : hw_by_skel(sector, length)) {
        auto skeleton = parse_skel(key, length, dimension);
        build_skel_basis(sector, skeleton);
        if (skeleton.gens.size() != static_cast<size_t>(dimension)) return 2;
        Probes().swap(skeleton.pr);
        source.dim += skeleton.gens.size();
        source.exact += dimension;
        source.sk.push_back(std::move(skeleton));
    }
    // At most source.dim subtractions, each less than P^2, occur per residue.
    if (source.dim > 8000000 || source.dim != static_cast<size_t>(source.exact)) return 2;
    std::cerr << "complete native source: " << source.dim << " coordinates; "
              << now()-started << " seconds\n";
    RowProfile profile(source.dim);
    size_t height = 0, target_dimension = 0, target_skeletons = 0;
    const char* goal_text = std::getenv("SU3_NATIVE_MINOR_GOAL");
    const size_t minor_goal = goal_text ? std::stoull(goal_text) : 0;
    if (minor_goal > source.dim) throw std::runtime_error("Minor goal exceeds full source dimension");
    bool classical_sweep_complete = true;
    const char* checkpoint_path = std::getenv("SU3_NATIVE_CHECKPOINT_PATH");
    const auto checkpoint = [&](const char* stage, size_t completed_skeletons) {
        if (!checkpoint_path || !*checkpoint_path) return;
        const std::string pending = std::string(checkpoint_path) + ".writing";
        std::ofstream saved(pending, std::ios::binary | std::ios::trunc);
        if (!saved) throw std::runtime_error("Cannot open native checkpoint");
        saved << "{\"schema\":\"streamed-native-minor-checkpoint-v1\","
              << "\"stage\":\"" << stage << "\",\"prime\":" << P
              << ",\"seed\":" << seed << ",\"length\":" << length
              << ",\"cochains\":" << source.dim << ",\"evaluated_rows\":" << height
              << ",\"visited_target_skeletons\":" << completed_skeletons
              << ",\"sector\":[";
        for (int i = 0; i < 5; ++i) { if (i) saved << ","; saved << weight[i]; }
        saved << "],\"minor\":";
        profile.print(saved);
        saved << ",\"seconds\":" << now()-started << "}\n";
        saved.close();
        if (!saved || std::rename(pending.c_str(), checkpoint_path))
            throw std::runtime_error("Cannot publish native checkpoint");
    };
    checkpoint("complete_source", 0);
    if (length < sector.Ymax && source.dim) {
        for (const auto& [key, dimension] : hw_by_skel(sector, length+1)) {
            Lev target;
            target.Y = length+1;
            target.sk.push_back(parse_skel(key, target.Y, dimension));
            auto& skeleton = target.sk.front();
            target_dimension += dimension;
            ++target_skeletons;
            // Every target skeleton is present. More functionals than its
            // full dimension make a rank lower bound, without a target basis.
            for (i64 start = 0; start < dimension+MARGIN; start += 32) {
                const int count = static_cast<int>(std::min<i64>(32, dimension+MARGIN-start));
                skeleton.pr.clear();
                add_probes(skeleton, skeleton.pr, count, false);
                skeleton.piv.resize(count);
                std::iota(skeleton.piv.begin(), skeleton.piv.end(), 0);
                target.dim = count;
                const auto batch = q0_rows(sector, source, target);
                if (batch.size() != target.dim) return 2;
                for (const auto& evaluated : batch) profile.insert(evaluated, height++);
                checkpoint("classical_partial", target_skeletons);
                if (minor_goal && profile.rank() >= minor_goal) {
                    classical_sweep_complete = false;
                    break;
                }
            }
            checkpoint("classical_partial", target_skeletons);
            std::cerr << "saved classical minor: " << profile.rank() << " / " << source.dim
                      << "; skeletons " << target_skeletons << "; " << now()-started << " seconds\n";
            if (!classical_sweep_complete) break;
        }
    } else if (length < sector.Ymax) {
        for (const auto& [key, dimension] : hw_by_skel(sector, length+1)) {
            target_dimension += dimension;
            ++target_skeletons;
        }
    }
    const size_t visited_target_skeletons = target_skeletons;
    checkpoint(classical_sweep_complete ? "classical_complete" : "classical_minor_goal_reached", visited_target_skeletons);
    target_dimension = 0;
    target_skeletons = 0;
    if (length < sector.Ymax) {
        for (const auto& [key, dimension] : hw_by_skel(sector, length+1)) {
            target_dimension += dimension;
            ++target_skeletons;
        }
    }
    const size_t outgoing_rows = height;
    std::cerr << "literal classical rows: " << height << "; rank " << profile.rank()
              << "; " << now()-started << " seconds\n";
    print_head("streamed_native_Cartan_minor", weight, sector, seed);
    std::cout << ",\"calculation\":\"" << mode << "\",\"length\":" << length
              << ",\"cochains\":" << source.dim << ",\"target_cochains\":" << target_dimension
              << ",\"target_skeletons\":" << target_skeletons
              << ",\"visited_target_skeletons\":" << visited_target_skeletons
              << ",\"classical_functional_sweep_complete\":" << (classical_sweep_complete ? "true" : "false")
              << ",\"minor_goal\":" << minor_goal
              << ",\"outgoing_rows\":" << outgoing_rows << ",\"outgoing\":";
    profile.print();
    std::cout.flush();
    if (mode == "joint") {
        size_t offset = 0;
        for (auto& skeleton : source.sk) {
            const size_t width = skeleton.gens.size();
            const int count = static_cast<int>(width)+MARGIN;
            skeleton.dg.clear();
            add_probes(skeleton, skeleton.dg, count, true);
            std::vector<std::vector<u32>> rows(count, std::vector<u32>(width));
            for (size_t i = 0; i < width; ++i) {
                std::vector<u64> values;
                eval_all(sector, skeleton, skeleton.gens[i], skeleton.dg, count, values);
                for (int k = 0; k < count; ++k) rows[k][i] = static_cast<u32>(values[k]);
            }
            for (const auto& values : rows) {
                std::vector<u32> row(source.dim);
                std::copy(values.begin(), values.end(), row.begin()+offset);
                profile.insert(row, height++);
            }
            offset += width;
            checkpoint("Cartan_partial", visited_target_skeletons);
        }
        if (offset != source.dim) return 2;
        checkpoint("all_Cartan_rows_added", visited_target_skeletons);
        std::cout << ",\"joint_rows\":" << height << ",\"outgoing_and_Cartan\":";
        profile.print();
    }
    std::cout << ",\"seconds\":" << now()-started << "}\n";
    return 0;
}
