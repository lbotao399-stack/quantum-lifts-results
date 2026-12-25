// clang-format off
#include "batched.hpp"
#include "closepanel.hpp"
#include "solve.cpp"
#include "split.cpp"
#include "streamcup.hpp"
// clang-format on
void solve_open(View U, View D) { solve(U, D, false, false); }
static Matrices basis(Paths &p, int y, int h) {
  auto C = zeros(p.spaces(y), h);
  ifstream seed(serial(p.t) + ".seed", ios::binary);
  int n;
  assert(seed.read((char *)&n, 4) && n == h);
  for (auto &[w, X] : C)
    assert(seed.read((char *)X[0], X.size()));
  assert(seed.peek() == EOF);
  return C;
}
static void write(const string &name, const Matrices &src) {
  ofstream f(name, ios::binary);
  assert(f);
  for (auto &[w, A] : src)
    assert(f.write((char *)A[0], A.size()));
  f.close();
  assert(f);
}
static void closed(Paths &p, const Matrices &X, int y) {
  auto h = p.spaces(y + 1);
  auto z = zeros(h, X.begin()->second.n);
  Splits q(p);
  for (auto &[w, B] : X)
    if (B.any())
      for (auto &t : targets(w))
        if (h.count(t)) {
          if (w == add_one(t, 2))
            pair_panel(q, w, t, B, z.at(t));
          else
            q.apply(w, t, B, z.at(t), false);
        }
  for (auto &[w, B] : z)
    assert(!B.any());
  printf("closed %s %d %d x %d\n", serial(p.t).c_str(), y, size_of(h),
         X.begin()->second.n);
}
int main(int argc, char **argv) {
  assert(argc == 1 || (argc == 2 && string(argv[1]) == "--products"));
  setvbuf(stdout, nullptr, _IOLBF, 0);
  read_tables("table");
  frame_cap = 115ull << 20;
  Paths s({9, 5, 5}, 1), v({8, 4, 4, 2}, 1);
  auto X = basis(s, 12, 5);
  closed(s, X, 12);
  auto classes = zeros(s.spaces(12), 6);
  int n = 0;
  for (auto [shape, y, h] :
       vector<tuple<Shape, int, int>>{{{8, 5, 5}, 12, 1},
                                      {{9, 5, 4}, 12, 2},
                                      {{7, 5, 5}, 10, 1},
                                      {{8, 5, 4}, 10, 1}}) {
    Paths p(shape, 1);
    auto A = basis(p, y, h);
    closed(p, A, y);
    auto B = zeros(s.spaces(12), h);
    StreamCup{p, s, 19 - degree(shape), 0}.run_panel(A, B);
    for (auto &[w, M] : B)
      classes.at(w).col(n, h).assign(M);
    n += h;
  }
  assert(n == 5);
  ifstream input("IEE.cycle", ios::binary);
  for (auto &[w, M] : classes) {
    Mat A(M.m, 1);
    assert(input.read((char *)A[0], A.size()));
    M.col(n, 1).assign(A);
  }
  assert(input.peek() == EOF);
  closed(s, classes, 12);
  write("proper.bin", classes);
  if (argc == 2)
    return 0;
  ifstream cas("casimir");
  Fan action(s, v, cas);
  auto all = zeros(v.spaces(12), 5);
  for (int i = 0; i < 5; i++) {
    Matrices A;
    for (auto &[w, M] : X)
      A.emplace(w, Mat(M.col(i, 1)));
    auto Y = action.run(A, 12);
    for (auto &[w, M] : Y)
      all.at(w).col(i, 1).assign(M);
    printf("first %d at %.2f mem%zu\n", i, now(), active_bytes >> 20);
  }
  action.store.clear();
  for (auto &[w, m] : v.parts)
    m.tools.clear();
  closed(v, all, 12);
  write("first.bin", all);
}
