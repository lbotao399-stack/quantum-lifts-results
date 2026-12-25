#include "col.hpp"
int rankof(View v) { return Factor(Mat(v)).r; }
using PairKey = pair<Part, int>;
// Move the horizontal strip past the spectator hook.
LinesV move_hook(const Part &z, const Part &s, const Part &t, int l) {
  LinesV x;
  auto V = unpackhook(s, t, l);
  for (auto &[p, h] : strip(z, s, false))
    for (auto &[w, f] : V)
      inc(x[p + w], h.first * f);
  for (int i = 0; i < degree(t) - degree(s); i++)
    for (int j = i + 1; j >= i; j--)
      x = moveone(z, x, j);
  return x;
}
int project_hook(const Part &z, const Part &v, const Part &t, int m,
                 const LinesV &x) {
  LinesV y;
  int k = degree(v) - degree(z);
  for (auto &[p, h] : strip(v, t, false))
    for (auto &[w, f] : x)
      if (w.substr(k) == p)
        inc(y[w.substr(0, k)], f * h.second);
  return packhook(z, v, 1, m, y);
}
// Score the deleted columns on the same quotient as the parent.
Mat deleted(const Part &v, Poly X, Closed C, int n) {
  auto &b = readplane(v, 2);
  auto &all = total.at({v, 2});
  auto &loc = hook_rows.at({v, 2});
  Mat M(all.m, n);
  auto check = actop(v, X, 0);
  for (auto &[key, Y] : C) {
    auto &[s, l] = key;
    auto &h = readplane(s, 1);
    auto Z = pack(h.w, Y, n);
    auto H = mm(h.L, Z);
    if (h.h()) {
      M.row(loc.at(key), h.h()).assign(H);
      addmul(Z, h.R, H, -1);
    }
    polyadd(check, circle(s, v, l, Y), -1);
    if (!Z.any())
      continue;
    Section solve;
    solve.read(s, 1);
    auto &a = readplane(s, 0);
    auto S = unpack(a.w, solve(Z));
    auto F = actop(s, S, 0);
    polyadd(F, unpack(h.w, Z), -1);
    compact(F);
    zeroOperator(F, s);
    polyadd(X, circle(s, v, l, S), -1);
  }
  compact(check);
  zeroOperator(check, v);
  M.row(0, b.h()).assign(mm(b.L, pack(b.w, X, n)));
  auto L = tr(Factor(tr(all)).kernel());
  assert(L.m == 1);
  return mm(L, M);
}
void run(Part t) {
  auto &b = readplane(t, 2);
  File f("trial" + serial(t), false), full("both" + serial(t), false);
  assert(f.integer() == P && full.integer() == P);
  auto M = full.matrix();
  auto K = Factor(Mat(M)).kernel();
  int u = b.h(), n = K.n;
  auto X = mm(b.R, K.row(0, u));
  Closed all;
  vector<Mat> evaluations;
  auto a = part("EBBB");
  while (f.integer()) {
    auto s = f.shape();
    int l = f.integer();
    auto lift = f.matrix();
    auto &g = readplane(s, 1);
    assert(g.h() == lift.n);
    auto Z = K.row(u, lift.n);
    addmul(X, lift, Z, 1);
    all[{s, l}] = unpack(g.w, mm(g.R, Z));
    if (s == a) {
      auto &E = lower.at({s, 1});
      auto L = tr(Factor(tr(E)).kernel());
      assert(L.m == 1);
      evaluations.push_back(mm(L, Z));
    }
    u += lift.n;
  }
  assert(M.n == u);
  auto U = unpack(b.w, X);
  auto q = actop(t, U, 0);
  for (auto &[key, Y] : all)
    polyadd(q, circle(key.first, t, key.second, Y), -1);
  compact(q);
  zeroOperator(q, t);
  cout << "products " << serial(t) << " " << M.n << " " << K.n << " hooks "
       << rankof(rowstack(evaluations, n)) << flush;
  auto D = differentiate(t, U, 17);
  for (auto v : {part("ECBB"), part("FBBB"), part("EBBBA")}) {
    if (!horizontal(v, t) || !inside(v, t))
      continue;
    Closed C;
    for (auto &[key, Y] : all) {
      auto &[s, l] = key;
      for (auto &[z, P] : differentiate(s, Y, 17)) {
        if (!inside(z, v))
          continue;
        auto x = move_hook(z, s, t, l);
        for (int j = 0; j < hook(z, v, 1).n(); j++) {
          int c = project_hook(z, v, t, j, x);
          if (c)
            polyadd(C[{z, j}], P, c);
        }
      }
    }
    auto V = deleted(v, D[v], C, n);
    cout << " via " << serial(v) << " " << rankof(V) << flush;
    evaluations.push_back(std::move(V));
  }
  cout << " joint " << rankof(rowstack(evaluations, n)) << endl;
}
int main(int argc, char **argv) {
  input("scalar.tab");
  directory = "part1";
  readins();
  setvbuf(stdout, nullptr, _IOLBF, 0);
  vector<Part> all;
  for (auto &it : filesystem::directory_iterator(directory)) {
    auto f = it.path().filename().string();
    if (!f.ends_with("-0.base"))
      continue;
    auto t = part(f.substr(0, f.find('-')));
    if (degree(t) == 10)
      lower[{t, 0}] = eye(readplane(t, 0).h());
    if (degree(t) == 11)
      all.push_back(t);
  }
  sort(all.begin(), all.end());
  for (auto &t : all)
    test(t, 1);
  for (auto t : {part("ECBB"), part("FBBB"), part("EBBBA")})
    test(t, 2);
  for (int i = 1; i < argc; i++)
    run(part(argv[i]));
}
