#include "lower.hpp"
int main(int argc, char **argv) {
  assert(argc == 3);
  input(argv[1]);
  G[65] = {10, 0, 0, 'L'};
  directory = argv[2];
  readins();
  readloop();
  flowcap = 16;
  D = part("DBBB");
  B = part("BBBBB");
  check(part("DDBB"));
  auto t = part("JBBB");
  auto K = duals(t);
  assert(K.m == 23 && K.n == 6);
  vector<Mat> test;
  int n = scalar(t, 2).h;
  auto Y = scalar(t, 2).term.at(16);
  for (auto R : {vector<int>{6}, vector<int>{4, 2}, vector<int>{2, 4},
                 vector<int>{2, 2, 2}}) {
    auto s = t;
    auto X = Y;
    for (int r : R) {
      auto z = differentiate(s, X, r * 6 + 5);
      s[0] -= r;
      X = z[s];
    }
    assert(s == D);
    auto V = mm(mm(current, coordinates(X, n)), K);
    assert(V.any());
    test.push_back(V);
    cout << "q";
    for (int i : R)
      cout << " " << i;
    cout << " length16 " << P << " " << n << " " << K.n << " eval";
    for (int x : V.buf)
      cout << " " << x;
    cout << endl;
  }
  assert(Factor(rowstack(test, 6)).r == 1);
  cout << "peak " << resident() << " seconds " << now() << endl;
}
