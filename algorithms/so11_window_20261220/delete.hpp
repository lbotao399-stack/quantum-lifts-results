#pragma once
#include "insert.hpp"
map<Key, Plane> planes;
Plane &readplane(const Part &t, int p) {
  auto [it, ad] = planes.try_emplace({t, p});
  auto &v = it->second;
  if (ad)
    v.read(t, p);
  return v;
}
map<Part, Poly> differentiate(const Part &t, const Poly &X, int i) {
  // Derivative by the complete connected scalar row. The missing factor is
  // placed last. The branch label is the remaining Taylor shape.
  map<Part, Poly> out;
  for (auto &[w, A] : X) {
    int r = multiplicity(w, i);
    if (!r)
      continue;
    auto s = remove_one(w, i);
    if (toolBytes > 240ull * 1024 * 1024)
      clear_tools();
    for (auto &[v, g] : expose(w, {t, 0}, i)) {
      assert(!v.j);
      auto B = g.E.m ? mm(g.E, A) : Mat(A.row(g.p, g.n));
      if (B.any())
        out[v.s].emplace(s, scale(std::move(B), r));
    }
  }
  return out;
}
Mat rowstack(const vector<Mat> &a, int n) {
  int d = 0;
  for (auto &x : a) {
    assert(x.n == n);
    d += x.m;
  }
  Mat z(d, n);
  int i = 0;
  for (auto &x : a) {
    z.row(i, x.m).assign(x);
    i += x.m;
  }
  return z;
}
Mat deletion(const Part &t, int p, int k) {
  auto &g = readplane(t, p);
  if (!g.h())
    return Mat(0, 0);
  vector<Mat> rows;
  auto a = differentiate(t, unpack(g.w, g.R), 6 * k + 5);
  for (auto &[s, x] : a) {
    auto &b = readplane(s, p);
    if (b.h())
      rows.push_back(mm(b.L, pack(b.w, x, g.h())));
  }
  return rowstack(rows, g.h());
}
Mat scalar_primitive(const Part &t, int p) {
  auto &g = readplane(t, p);
  vector<Mat> z;
  for (int k = 2; k <= degree(t) - p - 12; k += 2)
    z.push_back(deletion(t, p, k));
  return Factor(rowstack(z, g.h())).kernel();
}
