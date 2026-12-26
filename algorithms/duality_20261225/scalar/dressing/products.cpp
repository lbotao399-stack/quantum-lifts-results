#include "append.hpp"
#include "on.hpp"
#include "planes.hpp"

#include "genuine.hpp"
#include "quartic.hpp"

Mat bottom(const Shape &t) {
  auto a = ideal(t, 11), b = ideal(t, 12), c = ideal(t, 13);
  auto y = genuine(a, b, c);
  assert(y.n == 1);
  return y;
}

int main(int argc, char **argv) {
  assert(argc == 3);
  frame_cap = 320ull << 20;
  start(argv);
  assert(sp && (P == 251 || P == 239));
  auto t = shape("IBBBB"), g = shape("GBBB"), e = shape("EBBBB");
  auto a = ideal(t, 15), b = ideal(t, 16), c = ideal(t, 17);
  assert(a.n == 49634 && b.n == 22238 && c.n == 3835);
  auto B = action(b, c, SPLIT);
  assert(rankOf(B) == c.n);
  cout << "terminal " << c.n << endl;

  auto G = bottom(g), E = bottom(e);
  auto low = ideal(g, 12), pr = ideal(e, 12);
  Mat x(b.n, 0);
  // Keep both the translated gain and the primitive. For the gain take
  // every possible intermediate shape between the two scalar pairs.
  for (auto n : {"GBBBB", "HBBBA", "IBBB"}) {
    auto v = ideal(shape(n), 14);
    x = hcat(x, cup(v, b, cup(low, v, G)));
  }
  auto w = ideal(shape("GBBBB"), 14);
  x = hcat(x, cup(w, b, cup(pr, w, E)));
  x = hcat(x, four(low, b, G));
  x = hcat(x, four(pr, b, E));
  assert(!mm(B, x).any());
  B.clear();

  // Use a smaller collection of columns. Its image in b is a subspace
  // of the true split image. No compression of the target is used.
  Fold f(a.n, series(b.n), b.n, 18364 + 64 - b.n);
  folding = &f;
  auto A = action(a, b, SPLIT);
  folding = nullptr;
  Factor Z(std::move(A));
  assert(Z.r == 18364);
  auto S = Z.dual(Mat(Z.A.m - Z.r, x.n), select_rows(x, Z.cols));
  auto Q = f.expand_rows(S);
  Z.A.clear();
  auto R = on(a, b, SPLIT, Q);
  R.view().plus(x, -1);
  assert(!select_rows(R, Z.cols).any());
  Vec ranks;
  for (int i = 0; i < x.n; i++)
    ranks.push_back(rankOf(R.col(0, i + 1)));
  assert(ranks == Vec({1, 2, 2, 3, 4, 4}));
  auto m = hcat(R.col(0, 3), R.col(4, 1));
  auto n = hcat(m, R.col(3, 1));
  assert(rankOf(m) == 3 && rankOf(n) == 4 && rankOf(R) == 4);
  assert(c.n + Z.r + 35 + rankOf(R) == b.n);
  cout << "Sp4 " << P << " split " << Z.r << " products";
  for (int v : ranks)
    cout << " " << v;
  cout << " gain " << rankOf(m) << " with primitive " << rankOf(n) << " total "
       << rankOf(R) << endl;
}
