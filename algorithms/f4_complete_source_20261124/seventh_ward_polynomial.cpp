// Exact forward substitution on weight spaces of symmetric powers of the native 26.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <gmpxx.h>
#include <iostream>
#include <map>
#include <stdexcept>
#include <vector>

using Weight = std::array<int, 4>;
using Word = std::array<unsigned char, 6>;
using Polynomial = std::vector<mpz_class>;

struct Edge { int child, root; mpz_class coefficient; };
struct Node { int weight, seed, colour, last_use; std::vector<Edge> edges; };
struct Step { int from, to, coefficient; };

class Substitution {
    int degree, binomial[32][7]{};
    std::array<Weight, 26> letter_weights;
    std::array<std::array<std::vector<std::pair<int, int>>, 26>, 52> actions;
    std::map<Weight, int> groups;
    std::vector<std::vector<Word>> words;
    std::vector<int> index, group;
    std::vector<Node> nodes;
    std::map<std::pair<int, int>, std::vector<Step>> transitions;

    int address(const Word& word) const {
        int result = 0;
        for (int k = 0; k < degree; ++k)
            result += binomial[word[k] + k][k + 1];
        return result;
    }

    void enumerate(Word& word, int k, int first, const Weight& w) {
        if (k == degree) {
            auto found = groups.find(w);
            if (found == groups.end()) return;
            const int slot = found->second, rank = address(word);
            if (index.at(rank) != -1) throw std::runtime_error("Repeated monomial");
            index[rank] = static_cast<int>(words[slot].size());
            group[rank] = slot;
            words[slot].push_back(word);
            return;
        }
        for (int letter = first; letter < 26; ++letter) {
            word[k] = letter;
            Weight next = w;
            for (int j = 0; j < 4; ++j) next[j] += letter_weights[letter][j];
            enumerate(word, k + 1, letter, next);
        }
    }

    const std::vector<Step>& action(int src, int dst, int root) {
        auto [it, fresh] = transitions.try_emplace({src, root});
        auto& steps = it->second;
        if (!fresh) return steps;
        for (int k = 0; k < static_cast<int>(words[src].size()); ++k) {
            const auto& word = words[src][k];
            for (int first = 0; first < degree;) {
                int stop = first + 1;
                while (stop < degree && word[stop] == word[first]) ++stop;
                for (auto [letter, coefficient] : actions[root][word[first]]) {
                    Word moved = word;
                    moved[first] = letter;
                    std::sort(moved.begin(), moved.begin() + degree);
                    int rank = address(moved);
                    if (group.at(rank) != dst) throw std::runtime_error("Wrong scalar-action weight");
                    steps.push_back({k, index[rank], (stop-first)*coefficient});
                }
                first = stop;
            }
        }
        return steps;
    }

    static void add_scaled(Polynomial& result, const Polynomial& input, const mpz_class& factor) {
        if (result.size() != input.size()) throw std::runtime_error("Incompatible weight spaces");
        for (size_t k = 0; k < input.size(); ++k)
            if (mpz_sgn(input[k].get_mpz_t()))
                mpz_addmul(result[k].get_mpz_t(), input[k].get_mpz_t(), factor.get_mpz_t());
    }

public:
    explicit Substitution(std::istream& in) {
        int nweights, nnodes;
        if (!(in >> degree >> nweights >> nnodes) || degree < 2 || degree > 6 || nweights < 1 || nnodes < 1)
            throw std::runtime_error("Invalid graph dimensions");
        for (auto& w : letter_weights) for (int& x : w) in >> x;
        for (int i = 0; i < nweights; ++i) {
            Weight w{};
            for (int& x : w) in >> x;
            if (!groups.emplace(w, i).second) throw std::runtime_error("Duplicate weight");
        }
        for (int i = 0; i < 32; ++i) {
            binomial[i][0] = 1;
            for (int j = 1; j <= std::min(i, 6); ++j)
                binomial[i][j] = binomial[i-1][j] + binomial[i-1][j-1];
        }
        words.resize(nweights);
        index.assign(binomial[25 + degree][degree], -1);
        group = index;
        Word word{};
        enumerate(word, 0, 0, Weight{});
        for (auto& root : actions) {
            int count;
            in >> count;
            for (int k = 0; k < count; ++k) {
                int src, dst, x;
                in >> src >> dst >> x;
                if (dst < 0 || dst >= 26) throw std::runtime_error("Invalid image letter");
                root.at(src).emplace_back(dst, x);
            }
        }
        nodes.resize(nnodes);
        for (int i = 0; i < nnodes; ++i) {
            auto& n = nodes[i];
            int count;
            in >> n.weight >> n.seed >> n.colour >> count;
            if (n.weight < 0 || n.weight >= nweights || n.seed < -1 || n.seed >= 4 ||
                n.colour < -1 || n.colour >= 52 || count < 0)
                throw std::runtime_error("Invalid node");
            n.last_use = i;
            for (int k = 0; k < count; ++k) {
                Edge e;
                in >> e.child >> e.root >> e.coefficient;
                if (e.child < 0 || e.child >= i || e.root < -1 || e.root >= 52)
                    throw std::runtime_error("Invalid descent edge");
                nodes[e.child].last_use = i;
                n.edges.push_back(std::move(e));
            }
        }
        if (!in) throw std::runtime_error("Truncated graph");
    }

    void check(std::istream& in, int relation) {
        std::array<std::map<int, mpz_class>, 4> seeds;
        int count;
        if (!(in >> count) || count < 0) throw std::runtime_error("Missing seed entries");
        for (int k = 0; k < count; ++k) {
            int channel;
            Word word{};
            mpz_class value;
            in >> channel;
            for (int j = 0; j < degree; ++j) {
                int letter;
                in >> letter;
                if (letter < 0 || letter >= 26 || (j && letter < word[j-1]))
                    throw std::runtime_error("Invalid symmetric monomial");
                word[j] = letter;
            }
            in >> value;
            seeds.at(channel)[address(word)] += value;
        }
        if (!in) throw std::runtime_error("Truncated relation");
        std::vector<Polynomial> values(nodes.size());
        for (int i = 0; i < static_cast<int>(nodes.size()); ++i) {
            const auto& n = nodes[i];
            auto& result = values[i];
            result.resize(words[n.weight].size());
            if (n.seed >= 0) {
                for (const auto& [rank, x] : seeds[n.seed]) {
                    if (group.at(rank) != n.weight) throw std::runtime_error("Wrong extremal seed weight");
                    result.at(index.at(rank)) = x;
                }
            }
            for (const Edge& e : n.edges) {
                const int src = nodes[e.child].weight;
                const auto& input = values[e.child];
                if (e.root < 0) {
                    if (src != n.weight) throw std::runtime_error("Wrong identity weight");
                    add_scaled(result, input, e.coefficient);
                } else {
                    Polynomial moved(result.size());
                    for (const Step& s : action(src, n.weight, e.root)) {
                        const auto* x = input[s.from].get_mpz_t();
                        if (!mpz_sgn(x)) continue;
                        auto* y = moved[s.to].get_mpz_t();
                        if (s.coefficient > 0) mpz_addmul_ui(y, x, s.coefficient);
                        else mpz_submul_ui(y, x, -s.coefficient);
                    }
                    add_scaled(result, moved, e.coefficient);
                }
            }
            if (n.colour >= 0) {
                if (std::any_of(result.begin(), result.end(), [](const mpz_class& x) { return x != 0; }))
                    throw std::runtime_error("Nonzero Ward coefficient on colour " + std::to_string(n.colour));
                std::cout << relation << ' ' << n.colour << ' ' << result.size() << '\n';
            }
            for (const auto& e : n.edges)
                if (nodes[e.child].last_use == i) Polynomial().swap(values[e.child]);
            if (n.last_use == i) Polynomial().swap(result);
        }
    }
};

int main(int argc, char** argv) {
    if (argc != 2) return 2;
    try {
        std::ifstream in(argv[1]);
        Substitution model(in);
        int relations;
        if (!(in >> relations) || relations < 1) throw std::runtime_error("Missing relations");
        for (int i = 0; i < relations; ++i) model.check(in, i);
        if (in >> std::ws && !in.eof()) throw std::runtime_error("Unexpected trailing input");
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
