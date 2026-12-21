#include "pair.hpp"
#include <iostream>
Shape shape(string s) {
  for (auto &i : s)
    i -= 64;
  return s;
}
Mat source(string t, int y, int h, int incoming) {
  Paths q(shape(t), 0);
  Splits op(q);
  Mat I = dense(op, q.spaces(y - 1), q.spaces(y));
  Mat A = dense(op, q.spaces(y), q.spaces(y + 1));
  assert(!mm(A, I).any() && Factor(Mat(I)).r == incoming);
  Mat K = Factor(Mat(A)).kernel();
  Factor F(hcat(I, K));
  assert(F.r == incoming + h);
  Vec v(F.cols.begin() + incoming, F.cols.end());
  for (int &x : v)
    x -= I.n;
  Mat S = select_cols(K, v);
  assert(!mm(A, S).any());
  cout << t << " incoming " << incoming << " total cycles " << K.n
       << " quotient " << S.n << endl;
  return S;
}

Mat harmonic() {
  Shape B{2}, C{3}, D{4};
  auto first = one(D, 0, 0);
  auto j = nodes[0].step.front().first;
  assert(nodes[0].step.size() == 1);
  auto second = one(C, j, 0);
  auto rec = mm(second->E, first->E);
  auto z = index1(B, j).find(0, 0);
  assert(z >= 0);
  auto q = rec.row(z, 1);
  auto h = Factor(Mat(q)).kernel();
  assert(h.m == 2 && h.n == 1 && !mm(q, h).any());
  cout << "trace " << int(q[0][0]) << " " << int(q[0][1]) << " harmonic "
       << int(h[0][0]) << " " << int(h[1][0]) << endl;
  return h;
}
using Recipe = tuple<Shape, int, int>;
map<Recipe, Matrices> hist;
map<int, Mat> gens;

map<int, Mat> columns;
void test(Shape t, int y, int nh) {
  string label = serial(t);
  Paths p(t, 0);
  auto space = p.spaces(y);
  auto n = size_of(space);
  if (!n)
    return;
  Mat all(n, 0);
  if (len(t) == 1 && y == degree(t) &&
      ((nh == 0 && y == 2) || (nh == 1 && y == 4)))
    all = gens.at(y);
  for (auto &[key, v] : hist) {
    auto &[s, k, e] = key;
    int h = degree(t) - degree(s);
    if ((h != 2 && h != 1) || e != nh || y != k + (h == 1 ? 0 : h) ||
        !horizontal(s, t))
      continue;
    Paths q(s, 0);
    int b = v.begin()->second.n;
    Mat w(n, b);
    for (int i = 0; i < gens.at(h).m; i++) {
      auto z = zeros(space, b);
      multiply(q, p, k, h, i, v, z);
      w.view().plus(gather(z), gens.at(h)[i][0]);
    }
    all = hcat(all, w);
  }
  if (!all.n)
    return;
  auto pivot = Factor(Mat(all));
  if (!pivot.r)
    return;
  auto q = select_cols(all, pivot.cols);
  hist[{t, y, nh}] = scatter(q, space);

  if (label == "DDDB" && y == 10)
    columns[nh] = q;
}

#include "triple.hpp"

int count(View X) {
  int u = 0;
  for (int i = 0; i < X.m; i++)
    for (int j = 0; j < X.n; j++)
      u += bool(X[i][j]);
  return u;
}
void compare(const Shape &top, const char *cas) {
  Paths t(top, 0), in(shape("EEE"), 0), out(shape("CCCBB"), 0);
  Splits L(t), L2(out);
  Mat X = source("EEE", 10, 4, 1144);
  ifstream file(cas), again(cas);
  Fan D(in, t, file), E(t, out, again);
  Mat J(size_of(t.spaces(10)), 4);
  for (int j = 0; j < 4; j++)
    J.col(j, 1).assign(gather(D.run(scatter(X.col(j, 1), in.spaces(10)), 10)));
  auto U = dense(L, t.spaces(9), t.spaces(10));
  auto M = hcat(hcat(J, columns.at(0)), columns.at(1));
  closed(L, scatter(M, t.spaces(10)), t.spaces(11));
  auto N = tr(Factor(tr(U)).kernel());
  Mat A = mm(N, J), B = mm(N, columns.at(0)), C = mm(N, columns.at(1));
  cout << P << " DDDB incoming " << U.m - N.m << " recipes " << B.n << " "
       << C.n << endl;
  assert(U.m - N.m == 7453);
  Vec rows;
  for (auto &q : {A, B, C, hcat(B, C), hcat(B, A), hcat(C, A)})
    rows.push_back(Factor(Mat(q)).r);
  assert((rows == Vec{1, 5, 3, 5, 5, 3}));
  cout << "first, even, odd, combined, even with first, odd with first";
  for (int r : rows)
    cout << " " << r;
  cout << endl;
  int j = Factor(Mat(A)).cols.front();
  assert(j == 2);
  auto Z = scatter(X.col(j, 1), in.spaces(10));
  auto V = E.run(scatter(J.col(j, 1), t.spaces(10)), 10);
  Two direct(in, out, D);
  Mat W(size_of(out.spaces(9)), 0);
  for (int k : {222, 123, 223}) {
    auto Y = gather(direct.run(Z, 10, k));
    cout << "active " << k << " nonzero " << count(Y) << endl;
    W = hcat(W, Y);
  }
  // Multiply all direct components by 84 in the signed coordinates.
  // Test nilpotence against the *independently* ordered second pair.
  Mat H(size_of(out.spaces(10)), 0);
  for (int k = 0; k < 3; k++) {
    auto Y = scatter(W.col(k, 1), out.spaces(9));
    auto J0 = zeros(out.spaces(10), 1);
    for (auto &[w, Y0] : Y)
      if (Y0.any())
        for (auto &v : targets(w))
          if (J0.count(v))
            L2.apply(w, v, Y0, J0.at(v), false);
    H = hcat(H, gather(J0));
  }
  Mat R = gather(V);
  auto F = Factor(hcat(H, R));
  assert(F.r == 3);
  auto K = F.kernel();
  assert(K.n == 1 && K[3][0] == 1);
  for (int k = 0; k < 3; k++) {
    assert(K[k][0] == 84);
    R.view().plus(H.col(k, 1), 84);
  }
  assert(!R.any());
  auto defect = gather(V);
  assert(count(defect) == (P == 251 ? 3572 : 3562));
  cout << "source " << j << " Q1 squared entries " << count(defect)
       << " defect rank " << F.r << " identity kernel";
  for (int i = 0; i < 4; i++)
    cout << " " << int(K[i][0]);
  cout << endl;
  assert(Factor(dense(L2, out.spaces(8), out.spaces(9))).r == 4716);
  assert(Factor(dense(L2, out.spaces(9), out.spaces(10))).r == 3121);
  cout << "CCCBB " << W.m << " - 4716 - 3121 = " << W.m - 4716 - 3121 << endl;
}
int main(int argc, char **argv) {
  assert(argc == 3);
  read_tables(argv[1]);
  gens = {{1, eye(1)}, {2, eye(1)}, {4, harmonic()}};
  auto top = shape("DDDB");
  for (auto &t : diagrams)
    if (inside(t, top)) {
      for (int y = 2; y <= min(10, degree(t)); y += 2)
        if (degree(t) - y <= degree(top) - 10)
          for (int n = 0; n <= 1; n++)
            test(t, y, n);
      flush_slots();
    }
  compare(top, argv[2]);
}
