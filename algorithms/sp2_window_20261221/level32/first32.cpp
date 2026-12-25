#include "../boundary/pair.hpp"
#include <iostream>
Shape shape(string s) {
  for (auto &i : s)
    i -= 64;
  return s;
}
Mat transfer(Paths &a, Paths &b, const Mat &v, int y) {
  auto z = zeros(b.spaces(y), v.n);
  multiply(a, b, y, 1, 0, scatter(v, a.spaces(y)), z);
  return gather(z);
}
Mat classes(Paths &a, int d, int i, int out, bool dual = false) {
  Splits S(a);
  Filter old;
  for (int y = 1; y <= 10; y++) {
    Filter cur(S, y, old.pivots);
    if (y == 10) {
      assert(old.rank == i && cur.rank == out && int(cur.free.size()) == d);
      auto L = old.left(cur.free), R = cur.right();
      closed(S, L, old.domain, true);
      closed(S, R, cur.image);
      assert(evaluate(L, R).view().isId());
      cout << serial(a.t) << " incoming " << i << " outgoing " << out
           << " quotient " << d << endl;
      return gather(dual ? L : R);
    }
    S.prune(y);
    cur.thin();
    old = std::move(cur);
  }
  abort();
}
Mat first(Paths &a, Paths &b, const Mat &v, const char *cas) {
  ifstream file(cas);
  Fan Q(a, b, file);
  Mat res(size_of(b.spaces(10)), v.n);
  for (int i = 0; i < v.n; i++)
    res.col(i, 1).assign(gather(Q.run(scatter(v.col(i, 1), a.spaces(10)), 10)));
  Splits Z(b);
  closed(Z, scatter(res, b.spaces(10)), b.spaces(11));
  return res;
}
void inspect(const string &name, const Mat &v) {
  auto F = Factor(Mat(v));
  cout << name << " " << v.m << " x " << v.n << " rank " << F.r;
  if (F.r)
    cout << " first " << F.rows[0] << " " << F.cols[0] << " "
         << int(v[F.rows[0]][F.cols[0]]);
  cout << endl;
}
int main(int argc, char **argv) {
  assert(argc == 3);
  read_tables(argv[1]);
  frame_cap = 160ull << 20;
  Paths e(shape("EEE"), 0), d(shape("DDDB"), 0), a(shape("FEE"), 0),
      b(shape("EDDB"), 0);
  auto C = classes(e, 4, 1144, 1729);
  auto D = first(e, d, C, argv[2]);
  auto X = classes(a, 7, 3083, 6240);
  auto X1 = transfer(e, a, C, 10);
  auto Y = first(a, b, X, argv[2]);
  auto Z = first(a, b, X1, argv[2]);
  auto T = transfer(d, b, D, 10);
  Splits S(b);
  closed(S, scatter(T, b.spaces(10)), b.spaces(11));

  auto L = classes(b, 43, 34231, 38316, true);
  Mat u = mm(tr(L), Y), v = mm(tr(L), Z), w = mm(tr(L), T);
  inspect("d1", u);
  inspect("d1 T", v);
  inspect("T d1", w);
  auto all = hcat(hcat(u, v), w);
  inspect("all", all);
  auto f = Factor(Mat(v));
  assert(f.r == 1 && Factor(Mat(u)).r == 1 && Factor(Mat(w)).r == 1 &&
         Factor(Mat(all)).r == 1);
  assert(u[0][0] == (P == 251 ? -1 : 73));
  assert(v[0][1] == (P == 251 ? 95 : -31));
  assert(w[0][1] == (P == 251 ? 100 : 10));
  {
    int i = f.rows[0], j = f.cols[0];
    int c = centre(w[i][j] * inv(v[i][j]));
    w.view().plus(v, -c);
    assert(!w.any() && centre(4 * c + 9) == 0);
    cout << "ratio " << c << " mismatch " << w.any() << endl;
  }
}
