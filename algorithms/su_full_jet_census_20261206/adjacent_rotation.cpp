// Keep only the two finite frames and the single classical differential between them.
#define N4_PARITY_HELPERS_ONLY
#include "unitary_parity.cpp"

int main(int argc, char **argv) {
    if (argc != 9 || !parse_gauge(argv[1])) return 1;
    int weight[5];
    for (int i = 0; i < 5; ++i) weight[i] = std::stoi(argv[i + 2]);
    if (weight[0] < weight[1] || weight[1] < weight[2] || weight[2] < 0 ||
        weight[3] < weight[4] || weight[4] < 0) return 1;
    P = std::stoull(argv[7]);
    if (P != 1000003 && P != 1000033) return 1;
    const u64 seed = std::stoull(argv[8]);
    if (!seed) return 1;
    RS = seed;
    MERS = false;
    HWCHECK = true;
    VERB = 0;
    NTHREADS = 1;
    set_mm();
    set_bmm();
    const Sector sector = make_sector(weight);
    init_all({sector});
    print_head("adjacent_rotation_minors", weight, sector, seed);
    std::cout << ",\"edges\":[";
    Lev current;
    build_lev(sector, current, 1);
    for (int length = 1; length <= sector.Ymax; ++length) {
        Lev next;
        if (length < sector.Ymax) build_lev(sector, next, length+1);
        if (length > 1) std::cout << ',';
        std::cout << "{\"length\":" << length << ",\"source\":" << current.dim
                  << ",\"target\":" << next.dim << ",\"minor\":";
        if (current.dim && next.dim)
            print_minor(q0_rows(sector, current, next), current.dim, true);
        else
            print_minor({}, current.dim, true);
        std::cout << '}';
        current = std::move(next);
    }
    std::cout << "]}\n";
}
