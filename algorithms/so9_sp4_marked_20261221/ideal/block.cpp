#include "matrices.cpp"
void test(Shape t, Shape s) {
  int y = degree(t) - 2;
  Space A(t, y), B(t, y + 1), C(s, y), D(s, y + 1);
  auto X = action(A, B, SPLIT);
  auto Y = action(C, D, SPLIT);
  cout << "classical " << serial(t) << " " << Factor(Mat(X)).r << " "
       << serial(s) << " " << Factor(Mat(Y)).r << " " << now() << endl;
  auto U = action(A, C, FIRST);
  auto V = action(B, D, FIRST);
  auto Z = mm(V, X);
  cout << "rank first composition " << Factor(Mat(Z)).r << endl;
  auto Q = mm(Y, U);
  Z.view().plus(Q);
  auto n = Factor(Mat(Z)).r;
  cout << "anticommutator " << n << " cpu " << now() << " rss " << resident()
       << endl;
  assert((n != 0) == (triple_sign < 0));
  if (n) {
    for (auto &[w, b] : A.places) {
      int bad = 0, total = 0;
      for (auto &[key, h] : b)
        for (auto &[j, v] : h.mix) {
          total++;
          bad += Z.col(j, h.n).any();
        }
      cout << "input " << serial(w) << " " << bad << " of " << total << endl;
    }
  }
}
int main(int argc, char **argv) {
  P = atoi(argv[2]);
  readin(argv[1]);
  if (argc == 6 && string(argv[5]) == "opposite") {
    triple_sign = -1;
    --argc;
  }
  for (int i = 3; i < argc; i += 2)
    test(shape(argv[i]), shape(argv[i + 1]));
}
