// Multiply the connecting class by the quadratic. Work on duals, where
// this deletes a closed quadratic circle with its multiplicity.
#include "ordinary.hpp"

#include "differentiate.hpp"
int main(int argc, char **argv) {
  input("scalar.tab");
  directory = "part1";
  readins();
  for (auto &it : filesystem::directory_iterator(directory)) {
    auto f = it.path().filename().string();
    if (!f.ends_with("-0.base"))
      continue;
    auto t = part(f.substr(0, f.find('-')));
    if (degree(t) == 12 || degree(t) == 14)
      lower[{t, 0}] = eye(readplane(t, 0).h());
  }
  auto r = part("GBBB");
  test(r, 1);
  auto &b = readplane(r, 1);
  auto &R = lower.at({r, 1});
  assert(R.n + 1 == b.h());
  for (int i = 1; i < argc; i++) {
    auto t = part(argv[i]);
    test(t, 1);
    auto &h = readplane(t, 1);
    auto &W = lower.at({t, 1});
    auto X = filesystem::exists("cross" + serial(t) + "-0")
                 ? File("cross" + serial(t) + "-0", false).matrix()
                 : Mat(0, h.h());
    auto K = Factor(Mat(X)).kernel();
    assert(!mm(X, W).any() && K.n == W.n + 1);
    auto Y = differentiate(t, unpack(h.w, h.R), 17);
    assert(Y.count(r));
    auto U = pack(b.w, Y.at(r), h.h());
    auto Z = mm(b.L, U);
    assert(mm(b.R, Z).buf == U.buf);
    auto L = tr(Factor(tr(R)).kernel());
    assert(L.m == 1);
    auto g = mm(L, Z);
    assert(mm(g, K).any() && !mm(g, W).any());
    cout << "quadratic " << serial(t) << " " << h.h() << " " << K.n << " "
         << W.n << " " << Factor(mm(g, K)).r << endl;
  }
}
