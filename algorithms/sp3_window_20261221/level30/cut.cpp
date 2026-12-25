#include "ordinary.hpp"
void run(const Part &u, int p) {
  auto &b = readplane(u, p + 2);
  int y = degree(u) - p - 1;
  Mat J(b.h(), 0);
  for (auto &[k, S] : parents_of(u, 1, y - 8))
    for (auto &s : S) {
      if (!filesystem::exists(fname(s, p, "base")))
        continue;
      auto &g = hook(s, u, 1);
      auto &l = readplane(s, p);
      if (!l.h())
        continue;
      auto X = unpack(l.w, l.R);
      zeroOperator(actop(s, X, 0), s);
      for (int j = 0; j < g.n(); j++) {
        auto F = circle(s, u, j, X);
        zeroOperator(actop(u, F, 0), u);
        auto W = mm(b.L, pack(b.w, F, l.h()));
        if (W.any())
          cout << "nonzero " << serial(s) << " " << j << " " << Factor(Mat(W)).r
               << endl;
        J = hcat(J, W);
      }
    }
  cout << "cut " << serial(u) << " " << y << " " << J.m << " " << J.n << " "
       << Factor(Mat(J)).r << endl;
}
int main(int argc, char **argv) {
  input("scalar.tab");
  directory = "part1";
  readins();
  for (int j = 1; j < argc; j++)
    run(part(argv[j]), 1);
}
