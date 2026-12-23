// clang-format off
#include "slots.cpp"
#include "solve.cpp"
#include "split.cpp"
#include "closepanel.hpp"
#include "streamcup.hpp"
#include <fstream>
#include <random>
// clang-format on
void solve_open(View U, View V) { solve(U, V, false, false); }
using Loc = pair<Shape, int>;
static void check(Paths &p, const Matrices &Z, int y) {
  auto high = p.spaces(y + 1);
  auto X = zeros(high, Z.begin()->second.n);
  Splits op(p);
  for (auto &[w, A] : Z)
    if (A.any())
      for (auto &v : targets(w))
        if (high.count(v)) {
          if (w == add_one(v, 2))
            pair_panel(op, w, v, A, X.at(v));
          else
            op.apply(w, v, A, X.at(v), false);
        }
  for (auto &[v, B] : X)
    assert(!B.any());
}
static void save(const string &path, const Matrices &X) {
  ofstream f(path, ios::binary);
  for (auto &[_, A] : X)
    assert(f.write((char *)A[0], A.size()));
  f.close();
  assert(f);
}
int main(int argc, char **argv) {
  setvbuf(stdout, nullptr, _IOLBF, 0);
  read_tables("table");
  assert((unitary == 3 || unitary == 4) && fold && P == 251);
  assert(argc == 1 ||
         (argc == 2 && string(argv[1]) == "stable" && unitary == 3));
  const int parity = unitary == 3 && argc == 1;
  frame_cap = 114ull << 20;
  ifstream fin("plan");
  int count;
  assert(fin >> count && count > 0);
  struct Target {
    Shape t;
    int y, h, keep, seed;
  };
  vector<Target> tasks(count);
  map<Loc, int> last;
  for (int i = 0; i < count; i++) {
    auto &[t, y, h, k, seed] = tasks[i];
    assert(fin >> t >> y >> h >> k);
    seed = 0;
    if (parity)
      assert(fin >> seed && (seed == 0 || seed == 1));
    for (char &a : t)
      a -= 64;
    for (auto &[u, j] : last) {
      auto &[s, m] = u;
      int n = degree(t) - degree(s);
      if (n > 0 && n <= unitary && m + (n == 1 ? 0 : n) == y &&
          horizontal(s, t))
        j = i;
    }
    assert(last.emplace(Loc{t, y}, i).second);
  }
  string extra;
  assert(!(fin >> extra) && fin.eof());
  map<Loc, Matrices> bank;
  mt19937 rng(251);
  for (int i = 0; i < count; i++) {
    auto &[t, y, h, k, seed] = tasks[i];
    Paths dst(t, (y % 2) ^ parity);
    auto v = dst.spaces(y);
    int n = size_of(v);
    assert(n);
    h = min(h, n);
    auto X = zeros(v, h);
    if (seed) {
      ifstream in(serial(t) + ".seed", ios::binary);
      int u;
      assert(in.read((char *)&u, 4) && u == h);
      for (auto &[w, A] : X)
        assert(in.read((char *)A[0], A.size()));
      assert(in.peek() == EOF);
      check(dst, X, y);
    } else if (t.size() == 1 && y <= unitary && degree(t) == y) {
      assert(!parity && y >= 2 && X.size() == 1 && h == n);
      X.begin()->second = eye(h);
    } else {
      int choices = 0;
      for (auto &[u, C] : bank) {
        auto &[s, m] = u;
        int d = degree(t) - degree(s);
        if (d < 1 || d > unitary || m + (d == 1 ? 0 : d) != y ||
            !horizontal(s, t))
          continue;
        Paths src(s, (m % 2) ^ parity);
        int width = C.begin()->second.n;
        for (int j = 0; j < (d == 1 ? 1 : dim(Shape(1, char(d)), d % 2)); ++j) {
          Mat M(width, h);
          for (int a = 0; a < width; ++a)
            for (int b = 0; b < h; b++)
              M[a][b] = centre(rng() % P);
          auto Z = zeros(v, width);
          StreamCup{src, dst, d, j}.run_panel(C, Z);
          if (n < (parity ? 3500 : 9000)) {
            auto direct = zeros(v, width);
            multiply(src, dst, m, d, j, C, direct);
            for (auto &[w, A] : Z)
              assert(A.buf == direct.at(w).buf);
          }
          for (auto &[w, A] : Z)
            addmul(X.at(w), A, M);
          ++choices;
        }
      }
      assert(choices);
    }
    if (k || n < 11000)
      check(dst, X, y);
    if (k)
      save(serial(t) + ".cols", X);
    printf("%d of %d %s %d %d x %d %.2f mem%zu\n", i + 1, count,
           serial(t).c_str(), y, n, h, now(), active_bytes >> 20);
    bank[{t, y}] = std::move(X);
    for (auto it = bank.begin(); it != bank.end();) {
      if (last.at(it->first) <= i)
        it = bank.erase(it);
      else
        ++it;
    }
    flush_slots();
  }
}
