// clang-format off
#include "slots.cpp"
#include "solve.cpp"
#include "split.cpp"
#include "closepanel.hpp"
#include "quadratic_lower.hpp"
#include <random>
#include <fstream>
// clang-format on
void solve_open(View U, View D) { solve(U, D, false, false); }
static Matrices delta(Paths &p, const Matrices &x, int y) {
  auto hi = p.spaces(y + 1);
  auto r = zeros(hi, x.begin()->second.n);
  Splits q(p);
  for (auto &[w, Z] : x)
    if (Z.any())
      for (auto &t : targets(w))
        if (hi.count(t)) {
          if (w == add_one(t, 2))
            pair_panel(q, w, t, Z, r.at(t));
          else
            q.apply(w, t, Z, r.at(t), false);
        }
  return r;
}
static Shape code(string x) {
  for (auto &y : x)
    y -= 64;
  return x;
}
int main(int argc, char **argv) {
  setvbuf(stdout, nullptr, _IOLBF, 0);
  read_tables("table");
  frame_cap = 108ull << 20;
  if (argc == 1) {
    mt19937 gen(871);
    int checked = 0;
    for (string tag : {"CCBB", "DDCB", "DDD", "EECB"})
      for (int b : {0, 1}) {
        Paths p(code(tag), b);
        for (int e : corners(p.t)) {
          Paths q(drop(p.t, e), b);
          for (int k : corners(q.t)) {
            Shape r = drop(q.t, k);
            if (!vertical(r, p.t))
              continue;
            Quadratic f{p, q, r};
            for (int y = 4; y <= degree(p.t) - 2; y++) {
              auto a = p.spaces(y), b0 = q.spaces(y), c = q.spaces(y + 1);
              if (!size_of(a) || !size_of(b0) || !size_of(c))
                continue;
              auto X = zeros(a, 2);
              for (auto &[w, A] : X)
                for (int i = 0; i < A.m; i++)
                  for (int j = 0; j < A.n; j++)
                    A[i][j] = centre(gen() % 251);
              auto B = zeros(b0, 2), C = zeros(c, 2);
              f.run(X, B);
              auto Q = delta(q, B, y);
              f.run(delta(p, X, y), C);
              for (auto &[w, W] : C) {
                W.view().plus(Q.at(w));
                if (W.any())
                  printf("fail %s %s %s %d y%d %s\n", tag.c_str(),
                         serial(q.t).c_str(), serial(r).c_str(), b, y,
                         serial(w).c_str());
                assert(!W.any());
                checked += W.size();
              }
            }
          }
        }
      }
    printf("commuted %d\n", checked);
    return 0;
  }
  assert(argc >= 7);
  string s = argv[1], t = argv[2];
  int sign = atoi(argv[3]), y = atoi(argv[4]), n = atoi(argv[5]);
  Paths p(code(s), sign), q(code(t), sign);
  auto a = p.spaces(y), b = q.spaces(y);
  Matrices X = zeros(a, n), Y = zeros(b, n * (argc - 6));
  ifstream f(s + ".seed", ios::binary);
  int h;
  assert(f.read((char *)&h, 4) && h == n);
  for (auto &[w, Z] : X)
    assert(f.read((char *)Z[0], Z.size()));
  assert(f.peek() == EOF);
  int i = 0;
  for (int k = 6; k < argc; k++) {
    auto z = zeros(b, n);
    Quadratic{p, q, code(argv[k])}.run(X, z);
    for (auto &[w, Z] : z)
      Y.at(w).col(i, n).assign(Z);
    i += n;
  }
  auto Q = delta(q, Y, y);
  for (auto &[w, Z] : Q)
    assert(!Z.any());
  ofstream g(t + ".bin", ios::binary);
  for (auto &[w, Z] : Y)
    assert(g.write((char *)Z[0], Z.size()));
  printf("closed %s %d by %d -> %d\n", t.c_str(), size_of(b), i,
         size_of(q.spaces(y + 1)));
}
