#include "fan.hpp"
#include <iostream>
Mat read(const char *file, int n, int k) {
  Mat V(n, k);
  FILE *f = fopen(file, "rb");
  assert(f);
  assert(fread(V.buf.data(), 1, V.size(), f) == V.size());
  assert(fgetc(f) == EOF);
  fclose(f);
  return V;
}
Matrices splitall(Splits &op, const Matrices &in, int y) {
  auto V = zeros(op.paths.spaces(y + 1), 1);
  for (auto &[w, A] : in)
    if (A.any())
      for (auto &t : targets(w))
        if (V.count(t))
          op.apply(w, t, A, V.at(t), false);
  return V;
}
int main(int argc, char **argv) {
  assert(argc == 4);
  read_tables(argv[1]);
  ifstream file(argv[2]);
  Shape a{5, 3, 3, 1, 1}, b{4, 2, 2, 2, 1, 1};
  Paths src(a, 0), dst(b, 0);
  Splits I(src), O(dst);
  auto X = read(argv[3], size_of(src.spaces(10)), 14);
  auto x = scatter(X.col(13, 1), src.spaces(10));
  for (auto &[w, M] : x)
    if (M.any())
      assert(w == Shape(3, 2));
  closed(I, x, src.spaces(11));
  assert(X.m == 14424 && gather(x).any());
  Fan J(src, dst, file);
  auto y = J.run(x, 10);
  closed(O, y, dst.spaces(11));
  auto v = gather(y);
  auto nz = count_if(v.buf.begin(), v.buf.end(), [](int x) { return x; });
  assert(nz == (P == 251 ? 1107 : 1103));
  auto B = dense(O, dst.spaces(9), dst.spaces(10));
  assert(B.m == 2277 && B.n == 4694);
  assert(Factor(Mat(B)).r == 1772 && Factor(hcat(B, v)).r == 1773);
  // Independent orientation, including every incoming column.
  Mat z = tr(Factor(tr(B)).kernel());
  assert(z.m == 505 && !mm(z, B).any());
  auto A = J.run(x, 10, 12), C = J.run(x, 10, 22);
  auto P12 = gather(A), P22 = gather(C);
  auto p = mm(z, P12), q = mm(z, P22);
  P12.view().plus(P22);
  assert(P12.buf == v.buf);
  // Negative controls: either term on its own fails closure.
  auto U = gather(splitall(O, A, 10)), V = gather(splitall(O, C, 10));
  assert(U.any() && V.any());
  U.view().plus(V);
  assert(!U.any());
  for (int i = 0; i < 47; i++)
    assert(!centre(p[i][0] + q[i][0]));
  int u = p[47][0], w = q[47][0];
  assert(u == (P == 251 ? 31 : 70) && w == (P == 251 ? -114 : 77));
  cout << P << " ECCAA -> DBBBAA nonzero entries " << nz
       << " incoming 2277 x 4694 rank 1772 augmented 1773 dual 47 terms " << u
       << " " << w << " value " << int(centre(u + w)) << endl;
  // A deterministic off-shell control at both relevant lengths.
  for (int y : {10, 11}) {
    auto M = zeros(src.spaces(y), 1);
    int m = 31;
    for (auto &t : M.at(Shape(13 - y, 2)).buf) {
      m = centre(m * 83 + 19);
      t = m;
    }
    auto a = gather(splitall(O, J.run(M, y), y)),
         b = gather(J.run(splitall(I, M, y), y + 1));
    assert(a.any() && b.any());
    a.view().plus(b);
    assert(!a.any());
  }
  cout << "Closure, both omission controls and anticommutator tests passed"
       << endl;
}
