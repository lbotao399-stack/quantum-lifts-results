#include "transpose.hpp"
void test(const Part &u, int p) {
  auto &b = readplane(u, p);
  int d = degree(u);
  int n = 0;
  vector<Mat> blocks;
  int rows = b.h();
  map<pair<Part, int>, int> layout;
  for (auto &[k, S] : parents_of(u, 1, d - p - 12))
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
  Projected eval(u, b);
  vector<Mat> boundaries;
  if (d == 18 && p == 2) {
    for (auto &[k, S] : parents_of(u, 1, d - 1 - 12))
      for (auto &s : S) {
        if (!filesystem::exists(fname(s, 0, "base")))
          continue;
        auto &h = readplane(s, 0);
        if (!h.h())
          continue;
        auto X = unpack(h.w, h.R);
        for (int i = 0; i < hook(s, u, 1).n(); i++) {
          Mat B(rows, h.h());
          eval.loop(B.row(0, b.h()), s, i, X, 1);
          boundaries.push_back(tr(B));
        }
      }
  }
  int br = Factor(rowstack(boundaries, rows)).r;
  blocks = std::move(boundaries);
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
      if (getenv("SHORT") && n >= rows - br &&
          Factor(rowstack(blocks, rows)).r == rows)
        return;
      auto X = unpack(a.w, a.R);
      Mat B(rows, a.h());
      View yd = B.row(0, b.h());
      auto closed = eval.change(yd, t, w, X);
      Components C;
      if (getenv("CHECK")) {
        C = changeSlot(t, w, u, X);
        cout << "check " << serial(t) << " " << serial(w) << " " << serial(u)
             << " p" << p << " " << C.raw.size() << " " << C.closed.size()
             << endl;
        testclass(u, p, C);
      }
      for (auto &[key, Y] : closed) {
        auto &[r, l] = key;
        auto &h = readplane(r, p - 1);
        Mat Z = pack(h.w, Y, a.h());
        Mat Q = mm(h.L, Z);
        if (h.h()) {
          B.row(layout.at(key), h.h()).assign(Q);
          addmul(Z, h.R, Q, -1);
        }
        if (p == 1) {
          assert(!Z.any());
          continue;
        }
        if (!Z.any())
          continue;
        Section solve;
        solve.read(r, p - 1);
        auto &v = readplane(r, p - 2);
        auto L = unpack(v.w, solve(Z));
        if (getenv("CHECK")) {
          auto H = actop(r, L, 0);
          polyadd(H, unpack(h.w, Z), -1);
          compact(H);
          zeroOperator(H, r);
        }
        int k = d - degree(r) - 1;
        eval.loop(yd, r, l, L, -sign(p - 2));
        if (getenv("CHECK")) {
          auto f = Loop(r, k, 1, 0, L).get(u);
          polyadd(C.raw, f[l], -sign(p - 2));
        }
      }
      if (getenv("CHECK"))
        assert(Mat(yd).buf == mm(b.L, pack(b.w, C.raw, a.h())).buf);
      if (getenv("TRACE"))
        cout << " at " << serial(u) << " " << p << " " << serial(t) << " "
             << serial(w) << " " << a.h() << " " << now() << " " << resident()
             << endl;
      n += a.h();
      blocks.emplace_back(tr(B));
    }
  };
  remove(remove, len(s) - 1, 2);
  auto T = rowstack(blocks, rows);
  Factor F{Mat(T)};
  int c = Factor(Mat(T.col(b.h(), rows - b.h()))).r;
  printf("op %s %d %d %d %d %d %d %d %.3f %ld\n", serial(u).c_str(), p,
         b.h() - br, F.r - c - br, rows - b.h(), c, n, br, now(), resident());
}
int main(int argc, char **argv) {
  input(argv[1]);
  directory = argv[2];
  readins();
  readloop();
  setvbuf(stdout, nullptr, _IOLBF, 0);
  for (int j = 3; j < argc; j++) {
    auto t = part(argv[j]);
    for (int p = 1; p <= degree(t) - 12; p++)
      if ((!getenv("EVEN") || (degree(t) - p) % 2 == 0) &&
          (!getenv("EXCESS") || atoi(getenv("EXCESS")) == p))
        test(t, p);
    if (basisBytes > 230e6)
      clear_frames();
    planes.clear();
  }
}
