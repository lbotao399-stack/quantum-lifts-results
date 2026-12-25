#include "closepanel.hpp"
#include "products.cpp"
#include "repack.hpp"
#include "slots.cpp"
#include "solve.cpp"
#include "split.cpp"
#include <fstream>
void solve_open(View U, View D) { solve(U, D, false, false); }
static Matrices read_file(Paths &p) {
  p.factor_runs = false;
  auto x = zeros(p.spaces(12), 1);
  ifstream f(serial(p.t) + ".cycles");
  assert(f);
  for (auto &[w, A] : x) {
    string s;
    int m, n;
    assert(f >> s >> m >> n && m == A.m && n == 2 && s == serial(w));
    for (int j = 0; j < m; j++) {
      int u, v;
      assert(f >> u >> v);
      A[j][0] = centre(v);
    }
  }
  string rest;
  assert(!(f >> rest) && f.eof());
  return x;
}
static Matrices prod(Paths &src, Paths &dst, int y, int n, const Matrices &x) {
  dst.factor_runs = false;
  assert(n == 1 || n == 2);
  auto z = zeros(dst.spaces(y + (n == 2 ? 2 : 0)), 1);
  multiply(src, dst, y, n, 0, x, z);
  return z;
}
static void check(Paths &p, const Matrices &x, int y) {
  auto hi = p.spaces(y + 1);
  auto r = zeros(hi, 1);
  Splits q(p);
  for (auto &[w, z] : x)
    if (z.any())
      for (auto &l : targets(w))
        if (hi.count(l)) {
          if (w == add_one(l, 2))
            pair_panel(q, w, l, z, r.at(l));
          else
            q.apply(w, l, z, r.at(l), false);
        }
  for (auto &[w, z] : r)
    assert(!z.any());
}
static void save(Paths &old, const string &file,
                 const vector<const Matrices *> &a) {
  Paths p(old.t, 0);
  p.factor_runs = true;
  vector<Matrices> b;
  for (auto v : a) {
    auto g = Repack{old, p, {}}.convert(*v);
    check(p, g, 14);
    b.push_back(std::move(g));
  }
  ofstream f(file, ios::binary);
  assert(f);
  for (auto &[w, x] : b.front()) {
    Mat X(x.m, b.size());
    for (int j = 0; j < X.n; j++)
      X.col(j, 1).assign(b[j].at(w));
    assert(f.write((char *)X[0], X.size()));
  }
  printf("saved %s at %.2f mem%zu\n", file.c_str(), now(), active_bytes >> 20);
}
int main() {
  setvbuf(stdout, nullptr, _IOLBF, 0);
  read_tables("table");
  frame_cap = 85ull << 20;
  Paths b({7, 7, 6}, 0), c({8, 7, 6}, 0), d({8, 7, 7}, 0), e({8, 8, 7}, 0);
  auto B = read_file(b);
  check(b, B, 12);
  auto D = prod(b, d, 12, 2, B);
  save(d, "HGG.cols", {&D});
  auto C = prod(b, c, 12, 1, B);
  auto X = prod(d, e, 14, 1, D), Y = prod(c, e, 12, 2, C);
  save(e, "HHG.cols", {&X, &Y});
}
