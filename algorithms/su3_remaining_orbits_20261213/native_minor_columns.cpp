// Literal minor columns of an unchanged complete native source frame.
// The full source is constructed and certified before selecting evaluated entries.
// RowProfile arithmetic is copied from the frozen native minor-goal driver;
// only the serialization of column indices maps back to the full source frame.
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

    void print(const std::vector<size_t>& full_columns, std::ostream& output = std::cout) const {
        auto sorted_columns = columns;
        for (auto& column : sorted_columns) column = full_columns.at(column);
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
    if (argc != 13 || std::string(argv[1]) != "SU3" || !parse_gauge(argv[1])) return 1;
    int weight[5];
    for (int i = 0; i < 5; ++i) weight[i] = std::stoi(argv[i+2]);
    if (weight[0] < weight[1] || weight[1] < weight[2] || weight[2] < 0 ||
        weight[3] < weight[4] || weight[4] < 0) return 1;
    const int length = std::stoi(argv[7]);
    P = std::stoull(argv[8]);
    const u64 seed = std::stoull(argv[9]);
    const std::string mode = argv[10];
    const std::string selection_path = argv[11];
    const size_t minor_goal = std::stoull(argv[12]);
    if ((P != 1000003 && P != 1000033) || !seed || (mode != "edge" && mode != "plan")) return 1;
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

    if (mode == "plan") {
        print_head("native_minor_columns_complete_dimension_plan", weight, sector, seed);
        std::cout << ",\"length\":" << length << ",\"source_skeletons\":[";
        size_t offset = 0; bool first = true;
        for (const auto& [key, dimension] : hw_by_skel(sector, length)) {
            if (!first) std::cout << ",";
            std::cout << "{\"key\":\"" << key << "\",\"offset\":" << offset
                      << ",\"dimension\":" << dimension << "}";
            offset += dimension; first = false;
        }
        std::cout << "],\"complete_source_dimension\":" << offset << "}\n";
        return 0;
    }

    // This is the complete native source construction, unchanged from the
    // registered full-column driver. No source generator is skipped here.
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
    if (source.dim > 8000000 || source.dim != static_cast<size_t>(source.exact)) return 2;
    std::cerr << "complete native source: " << source.dim << " coordinates; "
              << now()-started << " seconds\n";

    // The list is frozen in the prospective registration, in full-source
    // coordinate order. It selects entries of a full-map minor only.
    std::ifstream selection_file(selection_path);
    if (!selection_file) return 2;
    std::vector<size_t> full_columns;
    size_t index;
    while (selection_file >> index) {
        if (index >= source.dim || (!full_columns.empty() && index <= full_columns.back())) return 2;
        full_columns.push_back(index);
    }
    if (!selection_file.eof() || full_columns.empty() || minor_goal > full_columns.size()) return 2;
    Lev evaluated = source;
    evaluated.dim = full_columns.size();
    size_t offset = 0, retained = 0;
    for (size_t si = 0; si < source.sk.size(); ++si) {
        std::vector<Gen> generators;
        for (size_t local = 0; local < source.sk[si].gens.size(); ++local) {
            if (retained < full_columns.size() && full_columns[retained] == offset+local) {
                generators.push_back(source.sk[si].gens[local]);
                ++retained;
            }
        }
        // Every complete source skeleton remains represented among the
        // evaluated columns; its complete generators remain in source.
        if (generators.empty()) return 2;
        evaluated.sk[si].gens.swap(generators);
        offset += source.sk[si].gens.size();
    }
    if (offset != source.dim || retained != full_columns.size()) return 2;
    std::cerr << "selected literal minor columns: " << full_columns.size() << "; "
              << now()-started << " seconds\n";
    RowProfile profile(full_columns.size());
    size_t height = 0, visited_skeletons = 0;
    bool classical_sweep_complete = true;
    const char* checkpoint_path = std::getenv("SU3_NATIVE_CHECKPOINT_PATH");
    const auto checkpoint = [&](const char* stage) {
        if (!checkpoint_path || !*checkpoint_path) return;
        const std::string pending = std::string(checkpoint_path)+".writing";
        std::ofstream saved(pending, std::ios::binary|std::ios::trunc);
        if (!saved) throw std::runtime_error("Cannot open native checkpoint");
        saved << "{\"schema\":\"streamed-native-minor-selected-columns-checkpoint-v1\","
              << "\"stage\":\"" << stage << "\",\"prime\":" << P
              << ",\"seed\":" << seed << ",\"length\":" << length
              << ",\"cochains\":" << source.dim
              << ",\"evaluated_source_columns\":" << full_columns.size()
              << ",\"evaluated_rows\":" << height
              << ",\"visited_target_skeletons\":" << visited_skeletons << ",\"sector\":[";
        for (int i = 0; i < 5; ++i) { if (i) saved << ","; saved << weight[i]; }
        saved << "],\"minor\":";
        profile.print(full_columns, saved);
        saved << ",\"seconds\":" << now()-started << "}\n";
        saved.close();
        if (!saved || std::rename(pending.c_str(), checkpoint_path)) throw std::runtime_error("Cannot publish native checkpoint");
    };
    checkpoint("complete_source_and_registered_columns");
    if (length < sector.Ymax && source.dim) {
        for (const auto& [key, dimension] : hw_by_skel(sector, length+1)) {
            Lev target;
            target.Y = length+1;
            target.sk.push_back(parse_skel(key, target.Y, dimension));
            auto& skeleton = target.sk.front();
            ++visited_skeletons;
            for (i64 start = 0; start < dimension+MARGIN; start += 32) {
                const int count = static_cast<int>(std::min<i64>(32, dimension+MARGIN-start));
                skeleton.pr.clear();
                add_probes(skeleton, skeleton.pr, count, false);
                skeleton.piv.resize(count);
                std::iota(skeleton.piv.begin(), skeleton.piv.end(), 0);
                target.dim = count;
                const auto batch = q0_rows(sector, evaluated, target);
                if (batch.size() != target.dim) return 2;
                for (const auto& row : batch) profile.insert(row, height++);
                checkpoint("classical_partial");
                if (minor_goal && profile.rank() >= minor_goal) {
                    classical_sweep_complete = false;
                    break;
                }
            }
            std::cerr << "saved literal minor: " << profile.rank() << " / " << source.dim
                      << "; skeletons " << visited_skeletons << "; " << now()-started << " seconds\n";
            if (!classical_sweep_complete) break;
        }
    }
    checkpoint(classical_sweep_complete ? "classical_complete" : "classical_minor_goal_reached");
    size_t target_dimension = 0, target_skeletons = 0;
    if (length < sector.Ymax) {
        for (const auto& [key, dimension] : hw_by_skel(sector, length+1)) {
            target_dimension += dimension; ++target_skeletons;
        }
    }
    print_head("streamed_native_minor_columns", weight, sector, seed);
    std::cout << ",\"calculation\":\"edge\",\"length\":" << length
              << ",\"cochains\":" << source.dim << ",\"target_cochains\":" << target_dimension
              << ",\"target_skeletons\":" << target_skeletons
              << ",\"visited_target_skeletons\":" << visited_skeletons
              << ",\"classical_functional_sweep_complete\":" << (classical_sweep_complete ? "true" : "false")
              << ",\"minor_goal\":" << minor_goal
              << ",\"evaluated_source_columns\":" << full_columns.size() << ",\"selected_full_source_columns\":[";
    for (size_t i = 0; i < full_columns.size(); ++i) { if (i) std::cout << ","; std::cout << full_columns[i]; }
    std::cout << "],\"outgoing_rows\":" << height << ",\"outgoing\":";
    profile.print(full_columns);
    std::cout << ",\"seconds\":" << now()-started << "}\n";
    return 0;
}
