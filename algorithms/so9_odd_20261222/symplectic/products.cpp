// All allowed scalar quadratic products with an identity class at the new
// level.
#include "ordinary.hpp"
#include "differentiate.hpp"
void products(Part t, int i, vector<string> parents) {
  auto &b = readplane(t, i);
  auto X =
      filesystem::exists("cross" + serial(t) + "-" + to_string(i - 1))
          ? File("cross" + serial(t) + "-" + to_string(i - 1), false).matrix()
          : Mat(0, b.h());
  auto K = Factor(Mat(X)).kernel();
  auto Z = differentiate(t, unpack(b.w, b.R), 17);
  Mat H(0, b.h());
  for (auto &v : parents) {
    auto s = part(v);
    assert(horizontal(s, t));
    auto &a = readplane(s, i);
    auto &R = lower.at({s, i});
    auto f = tr(Factor(tr(R)).kernel());
    assert(f.m == 1);
    Mat g(1, b.h());
    if (Z.count(s)) {
      auto W = pack(a.w, Z.at(s), b.h());
      if (i == 1)
        assert(mm(a.R, mm(a.L, W)).buf == W.buf);
      zeroOperator(actop(s, Z.at(s), 0), s);
      g = mm(f, mm(a.L, W));
    }
    H = tr(hcat(tr(H), tr(g)));
  }
  auto Y = mm(H, K);
  if (i == 1)
    assert(!mm(H, lower.at({t, i})).any());
  cout << "delete " << serial(t) << " " << b.h() << " " << K.n << " " << H.m
       << " " << Factor(Mat(Y)).r << endl;
}
int main() {
  input("scalar.tab");
  directory = "part1";
  readins();
  for (auto &it : filesystem::directory_iterator(directory)) {
    auto f = it.path().filename().string();
    if (!f.ends_with("-0.base"))
      continue;
    auto s = part(f.substr(0, f.find('-')));
    if (degree(s) == 12 || degree(s) == 14)
      lower[{s, 0}] = eye(readplane(s, 0).h());
  }
  for (auto &it : filesystem::directory_iterator(directory)) {
    auto f = it.path().filename().string();
    if (!f.ends_with("-1.base"))
      continue;
    auto s = part(f.substr(0, f.find('-')));
    if (degree(s) == 13 || degree(s) == 15)
      test(s, 1);
  }
  for (string p : {"HBBB", "GCBB"})
    test(part(p), 2);
  products(part("GBBBB"), 1, {"GBBB", "EBBBB"});
  for (string p : {"FCBBB", "EDBBB"})
    products(part(p), 1, {"EBBBB"});
  products(part("JBBB"), 2, {"HBBB"});
  for (string p : {"ICBB", "HDBB"})
    products(part(p), 2, {"HBBB", "GCBB"});
  for (string p : {"HCCB", "GDCB", "GEBB"})
    products(part(p), 2, {"GCBB"});
}
