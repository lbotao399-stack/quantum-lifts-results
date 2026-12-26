#include "append.hpp"
#include "on.hpp"
#include "planes.hpp"
Mat readfile(string name, int rows, int cols) {
  ifstream f(name, ios::binary);
  assert(f);
  Mat a(rows, cols);
  f.read((char *)a.buf.data(), a.size());
  assert(f && f.peek() == EOF);
  return a;
}
decltype(last) full;
Space subspace(Shape s, int y, int r) {
  last = full;
  for (auto &[z, v] : last)
    erase_if(v, [&](auto &x) { return x[0] < 2 * r + 2; });
  return Space(s, y);
}
Mat inter(const Space &A, const Space &I, View x, View d, const Space &Y,
          const Shape &t) {
  auto v = Y.t, s = v;
  s.pop_back();
  Mat res(Y.n, 1);
  for (auto &b : back(v, 2, false)) {
    Mat q, z;
    for (auto &a : back(A.t, 3, true))
      if (horizontal(a, s) && horizontal(a, b)) {
        auto c = move_blocks(a, lift(a, A.t, t, true, false), 3, 2);
        int pre = coeff(c, lift(a, s, t, false, true), false);
        auto w = move_blocks(a, lift(a, s, v, false, false), 2, 2);
        int post = coeff(w, lift(a, b, v, false, false), false);
        int h = centre(pre * post);
        if (!h)
          continue;
        cout << "route " << serial(a) << " " << serial(b) << " " << pre << " "
             << post << " " << h << endl;
        cutshape = a;
        auto U = subspace(b, 12, 2), F = subspace(b, 13, 4);
        if (!z.n) {
          z = Mat(U.n, 1);
          q = Mat(F.n, 1);
        }
        z.view().plus(on(A, U, FIRST, x), h);
        q.view().plus(on(I, F, FIRST, d), h);
      }
    cutshape.clear();
    if (!z.n)
      continue;
    auto U = subspace(b, 12, 2), V = subspace(b, 13, 2), R = subspace(b, 12, 4),
         F = subspace(b, 13, 4), J = subspace(b, 11, 4);
    auto r = action(R, F, SPLIT);
    same(on(U, V, SPLIT, z), scale(insub(F, V, q), -1));
    auto L = allsymbols(U);
    // To use the commuting symbol, first reach the full universal
    // cohomology rank on cycles in this auxiliary frame.
    auto M = vstack(r, mm(L, insub(R, U, eye(R.n))));
    auto A0 = action(U, V, SPLIT);
    auto test = randomKer(A0, 40);
    assert(!mm(A0, test).any());
    auto sym = rankOf(mm(L, test));
    cout << "universal " << serial(b) << " " << sym << endl;
    assert(sym == (serial(b) == "EBBBB" ? 4 : serial(b) == "ECBBA" ? 10 : 14));
    auto rhs = vstack(scale(Mat(q), -1), mm(L, z));
    auto in = action(J, R, SPLIT);
    assert(!mm(M, in).any());
    cout << "route solve " << serial(b) << " " << R.n << " " << rankOf(in)
         << " " << rankOf(r) << " " << rankOf(M) << " " << rankOf(hcat(M, rhs))
         << " with " << L.m << endl;
    assert(rankOf(in) + rankOf(M) == R.n);
    auto col = solve(M, rhs);
    dump(serial(b), col);
    res.view().plus(cup(R, Y, col));
  }
  return res;
}
int main(int argc, char **argv) {
  start(argv);
  assert(!sp);
  full = last;
  auto s = shape("FCCB"), t = shape("FECB"), v = shape("EDBBB");
  auto K = subspace(s, 12, 3), I = subspace(s, 13, 4), Y = subspace(v, 14, 4);
  auto x = readfile("pre", K.n, 1), d = readfile("unit", I.n, 1);
  auto v0 = inter(K, I, x, d, Y, t);
  mark("sum", v0);
  auto E = subspace(t, 15, 4), F = subspace(v, 15, 4);
  auto e = cup(I, E, d);
  auto eq = on(Y, F, SPLIT, v0);
  eq.view().plus(on(E, F, FIRST, e));
  mark("consistency", eq);
  assert(!eq.any());
  dump("right", v0);
}
