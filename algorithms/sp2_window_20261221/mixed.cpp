#include "rank.hpp"
#include <iostream>
Shape shape(string s) {
  for (auto &i : s)
    i -= 64;
  return s;
}
Mat transfer(string a, string b, int y, const Mat &v) {
  Paths L(shape(a), 0), R(shape(b), 0);
  int h = degree(R.t) - degree(L.t);
  assert(h > 0 && h <= 2 && horizontal(L.t, R.t));
  int k = y + (h == 1 ? 0 : h);
  auto z = zeros(R.spaces(k), v.n);
  multiply(L, R, y, h, 0, scatter(v, L.spaces(y)), z);
  return gather(z);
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
int main(int argc, char **argv) {
  assert(argc == 2);
  read_tables(argv[1]);
  Mat x = source("CCCAA", 8, 3, 609), a = source("DCC", 8, 1, 103);
  Mat p = transfer("CCCAA", "ECCAA", 8, x);
  Mat b = transfer("DCCA", "ECCAA", 8, transfer("DCC", "DCCA", 8, a));
  Mat c = transfer("ECCA", "ECCAA", 10, transfer("DCC", "ECCA", 8, a));
  Mat m = hcat(hcat(p, b), c);
  Paths q(shape("ECCAA"), 0);
  Splits op(q);
  closed(op, scatter(m, q.spaces(10)), q.spaces(11));
  auto I = dense(op, q.spaces(9), q.spaces(10));
  auto Z = tr(Factor(tr(I)).kernel());
  assert(!mm(Z, I).any() && I.m - Z.m == 9025 && I.m == 13746);
  auto M = mm(Z, m);
  auto f = Factor(Mat(M));
  assert(f.r == 4 && !M.col(4, 1).any() && f.cols == Vec({0, 1, 2, 3}));
  cout << P << " incoming " << I.m - Z.m << " mixed "
       << Factor(Mat(M.col(0, 3))).r << " including kernel " << f.r << endl;
  for (int i = 0; i < f.r; i++) {
    int r = f.rows[i];
    cout << r;
    for (int j = 0; j < M.n; j++)
      cout << " " << (int)M[r][j];
    cout << endl;
  }
}
