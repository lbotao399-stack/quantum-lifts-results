#include "deform.hpp"
#include "scalar.hpp"
// Two scalar Taylor types. quad and mixed are distinct trace profiles.
Part D, B;
Shape quad(5, 17), mixed = Shape(3, 17) + char(29);
Mat coordinates(const Poly &x, int n) {
  Mat r(2, n);
  if (x.count(quad))
    r.row(0, 1).assign(x.at(quad));
  if (x.count(mixed))
    r.row(1, 1).assign(x.at(mixed));
  return r;
}
Mat duals(Part t) {
  const auto &f = scalar(t, 2);
  int d = degree(t);
  auto &b = readplane(t, 0);
  auto X = pack(b.w, f.term.at(d - 10), f.h);
  auto Y = mm(b.L, X);
  assert(mm(b.R, Y).buf == X.buf);
  auto m = Factor(Mat(Y));
  cout << "terminal " << serial(t) << " columns " << f.h << " restriction "
       << m.r << " vs " << b.h() << " ";
  assert(m.r == b.h());
  return m.kernel();
}
Mat current;
void check(Part t, string parent = "") {
  auto L = duals(t);
  auto &f = scalar(t, 2);
  auto z = differentiate(t, f.term.at(degree(t)), 17);
  Part s = parent.size() ? part(parent) : t;
  if (parent.size())
    z = differentiate(s, z.at(s), 17);
  if (z.count(D)) {
    auto M = mm(coordinates(z.at(D), f.h), L);
    if (serial(t) == "DDBB") {
      assert(M.n == 1 && M.any());
      current = tr(Factor(tr(M)).kernel());
      cout << "line " << int(current[0][0]) << " " << int(current[0][1]) << " ";
    }
    auto H = mm(current, M);
    assert(H.any() == (serial(t) != "DDBB"));
    cout << parent << " DBBB " << H.any() << " ";
  }
  if (z.count(B)) {
    assert(mm(z.at(B).at(quad), L).any());
    cout << "BBBBB " << mm(z.at(B).at(quad), L).any() << " ";
  }
  cout << endl;
}
void test(Part u) {
  auto &b = readplane(u, 1);
  int rows = b.h();
  map<Key, int> layout;
  for (auto &[k, S] : parents_of(u, 1, 2))
    for (auto &s : S)
      if (filesystem::exists(fname(s, 0, "base"))) {
        auto &x = readplane(s, 0);
        for (int j = 0; j < hook(s, u, 1).n(); j++) {
          if (x.h())
            layout[{s, j}] = rows;
          rows += x.h();
        }
      }
  assert(hook(D, u, 1).n() == 1);
  Mat M(rows + 2, 0);
  for (int i = 0; i < len(u); i++)
    for (int j = i + 1; j < len(u); j++) {
      auto w = u;
      w[i]--;
      w[j]--;
      if (!is_sorted(w.rbegin(), w.rend()))
        continue;
      while (!w.empty() && !w.back())
        w.pop_back();
      for (int r = 0; r <= len(w); r++) {
        if (r && width(w, r - 1) <= width(w, r))
          continue;
        auto t = w;
        if (r == len(w))
          t += char(0);
        t[r]++;
        auto &f = scalar(t, 2);
        if (!f.h)
          continue;
        Mat col(rows + 2, f.h);
        auto C = changeSlot(t, w, u, f.term.at(2));
        testclass(u, 1, C);
        if (b.h())
          col.row(0, b.h()).assign(mm(b.L, pack(b.w, C.raw, f.h)));
        for (auto &[key, Y] : C.closed) {
          auto &[s, l] = key;
          auto &g = readplane(s, 0);
          if (g.h())
            col.row(layout.at(key), g.h()).assign(mm(g.L, pack(g.w, Y, f.h)));
        }
        auto H = changeSlot(t, w, u, f.term.at(12));
        col.row(rows, 2).assign(coordinates(H.closed[{D, 0}], f.h));
        M = hcat(M, col);
      }
    }
  auto K = Factor(Mat(M.row(0, rows))).kernel();
  auto R = mm(M.row(rows, 2), K);
  auto y = mm(current, R);
  assert(y.any() && Factor(Mat(R)).r == 2 && M.n - K.n == rows);
  cout << "pair " << serial(u) << " rows " << rows << " columns " << M.n
       << " restriction " << M.n - K.n << " increment " << Factor(Mat(R)).r
       << " current " << y.any() << endl;
}
int main(int argc, char **argv) {
  assert(argc == 3);
  input(argv[1]);
  directory = argv[2];
  readins();
  readloop();
  flowcap = 14;
  D = part("DBBB");
  B = part("BBBBB");
  for (string n : {"DDBB", "DBBBB", "EBBBA", "FBBB"})
    check(part(n));
  check(part("HBBB"), "FBBB");
  check(part("GBBBA"), "FBBB");
  check(part("GBBBA"), "EBBBA");
  test(part("DDBBA"));
  test(part("EDBB"));
}
