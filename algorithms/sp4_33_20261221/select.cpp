// Restrict the second exterior pair to combinations with no scalar-circle
// insertion, then solve the remaining one-pair boundary.
#include "ordinary.hpp"
struct Trial {
  Part t, w;
  Mat P;
  int offset;
};
void run(Part u) {
  auto &b = readplane(u, 2);
  int n = 0;
  vector<Trial> A;
  int m = 0;
  map<pair<Part, Part>, int> offset;
  for (int i = 0; i < len(u); i++)
    for (int j = i + 1; j < len(u); j++) {
      auto w = u;
      w[i]--;
      w[j]--;
      if (!is_sorted(w.rbegin(), w.rend()))
        continue;
      while (!w.empty() && !w.back())
        w.pop_back();
      // Keep a subsystem with the full a priori row bound in every type.
      if (u == part("FEDA") && w == part("EDDA"))
        continue;
      for (int k : {2, 4})
        for (auto &r : remove_boxes(w, k - 1)) {
          if (!filesystem::exists(fname(r, 1, "base")))
            continue;
          auto &h = readplane(r, 1);
          assert(!offset.count({r, w}));
          offset[{r, w}] = m;
          if (h.h())
            cout << "circle " << serial(u) << " " << serial(w) << " "
                 << serial(r) << " " << h.h() << endl;
          m += h.h();
        }
      for (int l = 0; l <= len(w); l++) {
        if (l && width(w, l - 1) <= width(w, l))
          continue;
        Part t = w;
        if (l == len(t))
          t += char(0);
        t[l]++;
        if (!filesystem::exists(fname(t, 1, "base")))
          continue;
        auto &x = readplane(t, 1);
        if (!x.h())
          continue;
        if (!lower.count({t, 1}))
          test(t, 1);
        auto &known = lower.at({t, 1});
        if (!known.n)
          continue;
        A.push_back({t, w, mm(x.R, known), n});
        n += known.n;
      }
    }
  // Rows B distinguish the intermediate shape before hook projection.
  // Z is the ordinary open component after substitution.
  Mat B(m, n), Z(b.n(), n);
  for (auto &q : A) {
    auto &a = readplane(q.t, 1);
    auto X = unpack(a.w, q.P);
    auto C = changeSlot(q.t, q.w, u, X);
    Z.col(q.offset, q.P.n).assign(pack(b.w, C.raw, q.P.n));
    for (auto &[key, Y] : takeOne(q.t, q.w, X)) {
      auto &[s, i] = key;
      if (G[i].name != 'L')
        continue;
      auto &h = readplane(s.s, 1);
      auto R = pack(h.w, Y, q.P.n);
      auto V = mm(h.L, R);
      assert(mm(h.R, V).buf == R.buf);
      if (h.h())
        B.sub(offset.at({s.s, q.w}), q.offset, h.h(), q.P.n).assign(V);
    }
  }
  Factor X{Mat(B)};
  Mat V = X.kernel(), W = mm(Z, V);
  Factor Y{mm(b.L, W)};
  Mat K = mm(V, Y.kernel());
  auto D = mm(Z, K);
  Section sec;
  sec.read(u, 2);
  Mat pre = sec(D);
  auto &a = readplane(u, 1);
  auto res = unpack(b.w, D);
  polyadd(res, actop(u, unpack(a.w, pre), 0), -1);
  compact(res);
  zeroOperator(res, u);
  assert(!mm(B, K).any() && !mm(b.L, D).any());
  cout << "select " << serial(u) << " " << n << " " << m << " " << X.r << " "
       << b.h() << " " << Y.r << " " << K.n << " " << Factor(Mat(pre)).r
       << endl;
  File f("sub" + serial(u), true);
  f.integer(P);
  f.write(pre);
  f.integer(A.size());
  for (auto &q : A) {
    f.write(q.t);
    f.write(q.w);
    f.write(mm(q.P, K.row(q.offset, q.P.n)));
  }
}
int main(int argc, char **argv) {
  input("scalar.tab");
  directory = "part1";
  readins();
  for (auto &it : filesystem::directory_iterator(directory)) {
    auto f = it.path().filename().string();
    if (!f.ends_with("-0.base"))
      continue;
    auto t = part(f.substr(0, f.find('-')));
    if (degree(t) == 14)
      lower[{t, 0}] = eye(readplane(t, 0).h());
  }
  for (int j = 1; j < argc; j++)
    run(part(argv[j]));
}
