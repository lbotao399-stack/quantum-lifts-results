#pragma once
#include "endpoints.hpp"
static void pair_panel(Splits &op, const Shape &w, const Shape &l, View X,
                       View Y) {
  auto &p = op.paths;
  const auto &hi = p.layout(l).entry;
  int f = multiplicity(w, 2), k = X.n;
  for (auto &[key, b] : p.layout(w).entry) {
    auto &[s, a] = key;
    auto U = X.row(b.x, b.size());
    if (!U.any())
      continue;
    Mat Z(b.h, b.n * k);
    for (int i = 0; i < b.n; ++i)
      Z.col(i * k, k).assign(U.row(i * b.h, b.h));
    auto parts = expand_edge(p, s, a, w, 2, Z);
    for (auto &[head, R] : parts) {
      auto &[t, c, h] = head;
      auto it = hi.find({t, c});
      if (it == hi.end())
        continue;
      auto &A = op.first_pair(s, a, t, c, h);
      if (!A.any())
        continue;
      auto d = it->second;
      assert(d.h == R.m && d.n == A.m && b.n == A.n);
      Mat B(b.n, d.h * k);
      for (int i = 0; i < b.n; i++)
        View{B[i], d.h, k, k}.assign(R.col(i * k, k));
      addmul(View{Y[d.x], d.n, d.h * k, d.h * k}, A, B, f);
    }
  }
}
