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
#include "repack.hpp"
static Matrices fromtext(Paths &p, int n) {
  Paths plain(p.t, p.goal);
  plain.factor_runs = false;
  auto X = zeros(plain.spaces(12), n);
  ifstream f(serial(p.t) + ".cycles");
  for (auto &[w, z] : X) {
    string packet;
    int m, h;
    assert(f >> packet >> m >> h && packet == serial(w) && m == z.m && n == h);
    for (int i = 0; i < m; i++)
      for (int j = 0; j < h; j++) {
        int a;
        assert(f >> a);
        z[i][j] = centre(a);
      }
  }
  string extra;
  assert(!(f >> extra) && f.eof());
  auto Y = Repack{plain, p, {}}.convert(X);
  closed(p, Y, 12);
  return Y;
}
static Matrices times(Paths &p, Paths &q, const Matrices &A, int y) {
  auto B = zeros(q.spaces(y), A.begin()->second.n);
  StreamCup{p, q, degree(q.t) - degree(p.t), 0}.run_panel(A, B);
  return B;
}
static Matrices move_on(Paths &p, Paths &q, const Matrices &x) {
  auto B = zeros(q.spaces(13), 1);
  StreamCup{p, q, degree(q.t) - degree(p.t), 0}.run_panel(x, B);
  closed(q, B, 13);
  return B;
}
static void length13() {
  Paths h({8, 6, 5}, 0), t({9, 6, 6}, 0), s({9, 7, 6}, 0), r({9, 7, 7}, 0);
  auto X = basis(h, 11, 1);
  closed(h, X, 11);
  auto A = move_on(h, t, X);
  auto B = move_on(t, s, A);
  auto C = move_on(s, r, B);
  write("append.bin", C);
}
int main() {
  setvbuf(stdout, nullptr, _IOLBF, 0);
  read_tables("table");
  frame_cap = 92ull << 20;
  length13();
  Paths s({9, 7, 7}, 0), t({8, 7, 7}, 0), a({7, 7, 7}, 0), b({7, 7, 6}, 0),
      c({7, 7, 6}, 1), h({8, 7, 6}, 0);
  auto U = fromtext(a, 3), V = fromtext(b, 2);
  auto C = basis(c, 11, 1);
  closed(c, C, 11);
  auto A = times(a, s, U, 14);
  auto T = times(b, t, V, 14);
  closed(t, T, 14);
  auto B = times(t, s, T, 14);
  auto D = times(c, s, C, 14);
  auto H = times(b, h, V, 12);
  closed(h, H, 12);
  auto E = times(h, s, H, 14);
  auto X = zeros(s.spaces(14), 8);
  for (auto &[w, Z] : X) {
    Z.col(0, 3).assign(A.at(w));
    Z.col(3, 2).assign(B.at(w));
    Z.col(5, 1).assign(D.at(w));
    Z.col(6, 2).assign(E.at(w));
  }
  closed(s, X, 14);
  write("igs.bin", X);
}
