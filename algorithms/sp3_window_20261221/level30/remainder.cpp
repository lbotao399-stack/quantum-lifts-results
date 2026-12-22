#include "matrices.cpp"
int rankof(View A) { return Factor(Mat(A)).r; }
int main(int argc, char **argv) {
  assert(argc == 5);
  P = atoi(argv[2]);
  readin(argv[1]);
  Shape t = shape(argv[3]), u = shape(argv[4]);
  Space A(t, 12), B(t, 13), D(t, 14), E(u, 11), F(u, 12), G(u, 13);
  assert(A.n == 14584 && B.n == 14157 && E.n == 12725 && F.n == 12508);
  auto X = action(A, B, SPLIT);
  auto X2 = action(B, D, SPLIT);
  cout << "X " << rankof(X) << " X2 " << rankof(X2) << " square "
       << rankof(mm(X2, X)) << endl;
  assert(!mm(X2, X).any());
  X2 = Mat();
  auto Y = action(E, F, SPLIT);
  auto W = action(F, G, SPLIT);
  cout << "Y " << rankof(Y) << " W " << rankof(W) << " square "
       << rankof(mm(W, Y)) << endl;
  assert(!mm(W, Y).any());
  auto L = tr(Factor(tr(Y)).kernel());
  assert(!mm(L, Y).any());
  Y = Mat();
  auto U = action(A, F, FIRST);
  auto V = action(B, G, FIRST);
  int m = A.block.at(Shape(3, 2)).second;
  auto Z = mm(V, X.col(0, m));
  addmul(Z, W, U.col(0, m));
  assert(A.block.at(Shape(3, 2)).first == 0 && m == 11833);
  cout << "three-pair anticommutator " << rankof(Z) << endl;
  assert(!Z.any());
  auto K = Factor(Mat(X.col(0, m))).kernel();
  assert(K.n == 4224 && L.m == 4981 && !mm(X.col(0, m), K).any());
  cout << "kernel " << K.n << " cokernel " << L.m << endl;
  auto R = mm(mm(L, U.col(0, m)), K);
  Factor J{Mat(R)};
  cout << "rank " << J.r << endl;
  assert(J.r == 1);
  cout << "minor " << J.rows[0] << " " << J.cols[0] << " "
       << int(R[J.rows[0]][J.cols[0]]) << endl;
}
