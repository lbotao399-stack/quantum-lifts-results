#include "ordinary.hpp"
void run(const Part &u) {
  auto &b = readplane(u, 3);
  auto &a = readplane(u, 2);
  Section H;
  H.read(u, 3);
  File f("trial" + serial(u), true);
  f.integer(P);
  int number = 0;
  for (auto &[k, S] : parents_of(u, 1, 2))
    for (auto &s : S) {
      if (!filesystem::exists(fname(s, 1, "base")))
        continue;
      auto &g = hook(s, u, 1);
      auto &l = readplane(s, 1);
      if (!l.h())
        continue;
      auto X = unpack(l.w, l.R);
      zeroOperator(actop(s, X, 0), s);
      for (int j = 0; j < g.n(); j++) {
        auto F = circle(s, u, j, X);
        auto W = pack(b.w, F, l.h());
        auto lift = H(W);
        auto J = actop(u, unpack(a.w, lift), 0);
        polyadd(J, F, -1);
        compact(J);
        zeroOperator(J, u);
        f.integer(1);
        f.write(s);
        f.integer(j);
        f.write(lift);
        number += l.h();
      }
    }
  f.integer(0);
  cout << "prehook " << serial(u) << " " << number << endl;
}
int main(int argc, char **argv) {
  input("scalar.tab");
  directory = "part1";
  readins();
  for (int j = 1; j < argc; j++)
    run(part(argv[j]));
}
