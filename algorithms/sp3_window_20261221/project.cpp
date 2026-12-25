#include "deform.hpp"
map<Key, Mat> lower;
Poly circle(const Part &s, const Part &u, int ell, const Poly &X) {
  Poly out;
  auto &g = hook(s, u, 1);
  int k = degree(u) - degree(s) - 1;
  int i = 0;
  for (int j : basic)
    if (G[j].k == k && G[j].name == 'B')
      i = j;
  assert(i);
  for (int j = 0; j < int(g.u.size()); j++) {
    auto &w = g.u[j];
    int coeff = centre(-2 * g.E[j][ell]);
    if (!coeff)
      continue;
    for (auto &rule : insertion[i]) {
      int a = rule.a, b = rule.b;
      for (auto &[p, w0, f] : branch(s, w, u, widthw(b) - 1, 1)) {
        if (!horizontal(s, p))
          continue;
        Poly temp;
        append(temp, X, {s, 0}, {p, 0}, a, centre(coeff * f) * rule.f);
        append(out, temp, {p, 0}, {u, 0}, b, 1);
      }
    }
  }
  compact(out);
  return out;
}
void test(const Part &u, int p) {
  auto &b = readplane(u, p);
  int d = degree(u);
  int n = 0;
  vector<Mat> blocks;
  int rows = b.h();
  map<pair<Part, int>, int> layout;
  for (auto &[k, S] : parents_of(u, 1, d - p - 8))
    for (auto &s : S) {
      if (!filesystem::exists(fname(s, p - 1, "base")))
        continue;
      auto &x = readplane(s, p - 1);
      for (int j = 0; j < hook(s, u, 1).n(); j++) {
        if (x.h())
          layout[{s, j}] = rows;
        rows += x.h();
      }
    }
  if (!rows)
    return;

  Part s = u;
  auto remove = [&](auto &&self, int i, int m) -> void {
    if (m) {
      if (i < m - 1)
        return;
      self(self, i - 1, m);
      if (s[i] > width(s, i + 1)) {
        --s[i];
        self(self, i - 1, m - 1);
        ++s[i];
      }
      return;
    }
    auto w = s;
    while (!w.empty() && !w.back())
      w.pop_back();
    for (int i = 0; i <= len(w); i++) {
      if (i && width(w, i - 1) <= width(w, i))
        continue;
      auto t = w;
      if (i == len(t))
        t += char(0);
      t[i]++;
      if (!filesystem::exists(fname(t, p - 1, "base")))
        continue;
      auto &a = readplane(t, p - 1);
      if (!a.h())
        continue;
      auto &known = lower.at({t, p - 1});
      if (!known.n)
        continue;
      auto X = unpack(a.w, mm(a.R, known));
      Mat B(rows, known.n);
      auto C = changeSlot(t, w, u, X);

      auto rawcheck = getenv("VERIFY") ? actop(u, C.raw, 0) : Poly{};
      for (auto &[key, Y] : C.closed) {
        auto &[r, l] = key;
        auto &h = readplane(r, p - 1);
        Mat Z = pack(h.w, Y, known.n);
        Mat Q = mm(h.L, Z);
        if (h.h()) {
          B.row(layout.at(key), h.h()).assign(Q);
          addmul(Z, h.R, Q, -1);
        }
        if (getenv("VERIFY")) {
          if (p == 1)
            assert(!Z.any());
          zeroOperator(actop(r, Y, 0), r);
          polyadd(rawcheck, circle(r, u, l, Y), sign(p - 1));
        }
        // The only nonterminal correction has connected length two.
        assert(p == 1 || d - degree(r) == 3);
        if (p == 1 || !Z.any())
          continue;
        Section solve;
        solve.read(r, p - 1);
        auto &v = readplane(r, p - 2);
        auto S = unpack(v.w, solve(Z));
        if (getenv("VERIFY")) {
          auto D = actop(r, S, 0);
          polyadd(D, unpack(h.w, Z), -1);
          compact(D);
          zeroOperator(D, r);
        }
        polyadd(C.raw, circle(r, u, l, S), -sign(p - 2));
      }
      if (getenv("VERIFY")) {
        compact(rawcheck);
        zeroOperator(rawcheck, u);
      }
      if (b.h())
        B.row(0, b.h()).assign(mm(b.L, pack(b.w, C.raw, known.n)));
      n += known.n;
      blocks.emplace_back(tr(B));
    }
  };
  remove(remove, len(s) - 1, 2);
  auto T = rowstack(blocks, rows);
  auto F = Factor(Mat(T));
  auto G = Factor(tr(T.col(b.h(), rows - b.h())));
  int c = G.r;
  auto R = mm(tr(T.col(0, b.h())), G.kernel());
  auto K = Factor(Mat(R));
  assert(K.r + c == F.r);
  lower[{u, p}] = select_cols(R, K.cols);
  printf("op %s %d %d %d %d %d %d\n", serial(u).c_str(), p, b.h(), K.r,
         rows - b.h(), c, n);
}
int main(int argc, char **argv) {
  input(argv[1]);
  directory = argv[2];
  readins();
  setvbuf(stdout, nullptr, _IOLBF, 0);
  for (int j = 3; j < argc; j++) {
    auto t = part(argv[j]);
    if (!(degree(t) % 2))
      lower[{t, 0}] = eye(readplane(t, 0).h());
    for (int p = 1; p <= degree(t) - 8; p++)
      if ((degree(t) - p) % 2 == 0)
        test(t, p);
    planes.clear();
    if (basisBytes > 200e6)
      clear_frames();
  }
}
