#include "append.hpp"
#include "scalar.hpp"
#include "planes.hpp"
#include "on.hpp"
#include "measure.hpp"
#include "genuine.hpp"
Mat readfile(string name, int rows, int cols) {
  ifstream f(name, ios::binary);
  assert(f);
  Mat a(rows, cols);
  f.read((char *)a.buf.data(), a.size());
  assert(f && f.peek() == EOF);
  return a;
}

// The full codomain is kept. Only the source is compressed.
// Test all solutions with an independent application to the unfurled source.
Mat solveFold(const Space &a, const Space &b, View v) {
  int rank = sp ? 37560 : 33045;
  Fold f(a.n, series(b.n), b.n, rank + 64 - b.n);
  Mat z;
  {
    folding = &f;
    auto M = action(a, b, SPLIT);
    folding = nullptr;
    Factor L(std::move(M));
    assert(L.r == (sp ? 37560 : 33045));
    cout << "rank " << L.r << " " << now() << " " << resident() << endl;
    Mat seed(L.A.m - L.r, 10 + v.n);
    mt19937 g(423);
    for (auto &w : seed.buf)
      w = centre(g() % P);
    Mat S(L.r, seed.n);
    if (v.n)
      S.col(0, v.n).assign(select_rows(v, L.cols));
    z = f.expand_rows(L.dual(seed, S));
  }
  auto h = on(a, b, SPLIT, z);
  if (v.n)
    h.col(0, v.n).plus(v, -1);
  assert(!h.any());
  return z;
}
void first() {
  auto t = shape("FECB"), u = shape("EDBBB");
  Space a(t, 14), b(t, 15), d(u, 13), e(u, 14), f(u, 15);
  Mat rhs(b.n, 0);
  if (!sp)
    rhs = cup(Space(shape("FCCB"), 13), b, readfile("unit", 952, 1));
  auto Z = solveFold(a, b, rhs);
  auto q = on(a, e, FIRST, Z);
  dump("first", q);
  Mat v;
  if (sp) {
    Shape l = shape("EBBBB");
    Space x(l, 11), y(l, 12), z(l, 13);
    auto V = genuine(x, y, z);
    assert(V.n == 1);
    v = cup(y, e, V);
    dump("right", v);
  } else {
    v = readfile("right", e.n, 1);
    q.col(0, 1).plus(v, -1);
  }
  assert(!mm(action(e, f, SPLIT), q).any());
  auto in = action(d, e, SPLIT);
  assert(rankOf(in) == (sp ? 6248 : 4499));
  Factor T{hcat(in, q)};
  assert(T.r == (sp ? 6250 : 4500));
  Vec piv;
  for (int i : T.cols)
    if (i >= in.n)
      piv.push_back(i - in.n);
  cout << "chosen";
  for (int j : piv)
    cout << " " << j;
  cout << endl;
  Mat w;
  if (sp) {
    auto A = select_cols(q, piv);
    auto answer = solve(hcat(in, A), v);
    Mat x(answer.row(in.n, 2));
    assert(x.any());
    auto C = select_cols(Z, piv);
    w = hcat(mm(C, x), C);
  } else {
    int i = rankOf(hcat(in, q.col(1, 1))) > (sp ? 6248 : 4499) ? 1 : -1;
    for (int k = 2; k < q.n && i < 0; k++)
      if (rankOf(hcat(in, q.col(k, 1))) == 4499 + 1)
        i = k;
    assert(i > 0);
    auto answer = solve(hcat(in, q.col(i, 1)), q.col(0, 1));
    int r = answer[in.n][0];
    cout << "adjust " << i << " " << r << endl;
    Mat x(Z.col(0, 1));
    x.view().plus(Z.col(i, 1), -r);
    w = hcat(x, Z.col(i, 1));
  }
  // Verify both equations including every incoming column.
  auto split = on(a, b, SPLIT, w);
  if (!sp)
    split.col(0, 1).plus(rhs, -1);
  assert(!split.any());
  auto diff = on(a, e, FIRST, w.col(0, 1));
  diff.view().plus(v, -1);
  auto cert = solve(in, diff);
  same(mm(in, cert), diff);
  dump("check", cert);
  dump("part", w);
  cout << "solved " << (sp ? "C" : "B") << " " << P << " " << w.n << " "
       << now() << " " << resident() << endl;
}
int main(int argc, char **argv) {
  start(argv);
  if (string(argv[3]) == "first")
    first();
  else {
    Space a(shape("FECB"), 14);
    auto x = readfile("part", a.n, sp ? 3 : 2);
    assert(argc == 5);
    auto M = small_profile(a, x, argv[4]);
    dump("eval", M);
    mark("row", M);
  }
}
