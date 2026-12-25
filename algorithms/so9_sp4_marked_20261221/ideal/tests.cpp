#include "matrices.cpp"
Mat ker(const Space &a, const Space &b) {
  auto q = action(a, b, SPLIT);
  auto F = Factor(Mat(q));
  auto X = F.kernel();
  assert(!mm(q, X).any());
  cout << "kernel " << serial(a.t) << " rank " << F.r << " nullity " << X.n
       << endl;
  return X;
}
Mat co(const Space &a, const Space &b) {
  auto q = action(a, b, SPLIT);
  auto F = Factor(tr(q));
  auto X = tr(F.kernel());
  assert(!mm(X, q).any());
  cout << "cokernel " << serial(a.t) << " rank " << F.r << " codim " << X.m
       << endl;
  return X;
}
Mat ranker(const Mat &x) {
  auto f = Factor(Mat(x));
  int n = f.r;
  Vec r(f.rows.begin(), f.rows.begin() + n);
  auto a = select_cols(select_rows(x, r), f.cols);
  cout << "rank " << n << " on " << x.m << " by " << x.n << " ";
  if (n <= 6) {
    cout << "rows ";
    for (int i : r)
      cout << i << " ";
    cout << "cols ";
    for (int i : f.cols)
      cout << i << " ";
    cout << "minor ";
    for (int a0 : a.buf)
      cout << a0 << " ";
  }
  cout << "cpu " << now() << " rss " << resident() << endl;
  return a;
}
void first(Shape t, Shape s) {
  int y = degree(t) - 2;
  Space A(t, y), B(t, y + 1), C(s, y), E(s, y - 1);
  auto X = ker(A, B);
  auto Z = co(E, C);
  auto U = action(A, C, FIRST);
  auto h = mm(mm(Z, U), X);
  cout << "first " << serial(t) << " " << serial(s) << " ";
  ranker(h);
}
void second(Shape t, Shape m, Shape s) {
  int y = degree(t) - 2;
  Space A(t, y), B(t, y + 1), C(m, y), D(m, y - 1), E(s, y - 1), F(s, y - 2);
  auto X = ker(A, B);
  auto Z = co(F, E);
  auto U = action(A, C, FIRST);
  auto V = action(D, E, FIRST);
  auto Q = action(D, C, SPLIT);
  auto L = mm(Z, V);
  Factor q{Mat(Q)};
  cout << "middle rank " << q.r << endl;
  auto check = mm(L, q.kernel());
  cout << "freedom " << Factor(Mat(check)).r << endl;
  assert(!check.any());
  auto M = tr(q.dual(Mat(Q.m - q.r, L.m), tr(select_cols(L, q.cols))));
  assert(mm(M, Q).buf == L.buf);
  auto S = mm(U, X);
  auto J = mm(tr(Factor(tr(Q)).kernel()), S);
  cout << "preimage obstruction " << Factor(Mat(J)).r << endl;
  assert(!J.any());
  auto h = mm(M, S);
  cout << "second " << serial(t) << " " << serial(s) << " ";
  ranker(h);
}
int main(int argc, char **argv) {
  P = atoi(argv[2]);
  readin(argv[1]);
  for (int i = 3; i < argc;) {
    string how = argv[i++];
    if (how == "first") {
      first(shape(argv[i]), shape(argv[i + 1]));
      i += 2;
    } else if (how == "second") {
      second(shape(argv[i]), shape(argv[i + 1]), shape(argv[i + 2]));
      i += 3;
    } else
      assert(false);
  }
}
