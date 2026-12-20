#pragma once
#include "insert.hpp"
struct Family {
  int h = 0;
  // Signed excess of Taylor degree over the count of z-pairs
  vector<Poly> term;
};
void combine(Family &f, vector<vector<Poly>> &table) {
  int n = 0, total = 0;
  Vec a;
  for (auto &v : table) {
    int r = 0;
    for (auto &x : v) {
      for (auto &[w, M] : x) {
        if (r)
          assert(r == M.n);
        r = M.n;
      }
    }
    n = max(n, int(v.size()));
    a.push_back(r);
    total += r;
  }
  f.term.resize(n);
  for (int j = 0, m = 0; j < int(table.size()); j++) {
    auto &v = table[j];
    for (int i = 0; i < int(v.size()); i++)
      for (auto &[w, M] : v[i]) {
        auto [it, ad] = f.term[i].try_emplace(w, M.m, total);
        it->second.col(m, a[j]).assign(M);
      }
    m += a[j];
  }
  table.clear();
  f.h = total;
  if (!total)
    return;
  // Restrict to independent coefficient arrays.
  int h = 0;
  for (auto &x : f.term)
    for (auto &[w, M] : x)
      h += M.m;
  if (total == 1)
    return;
  Mat M(h, total);
  int i = 0;
  for (auto &x : f.term)
    for (auto &[w, B] : x) {
      M.row(i, B.m).assign(B);
      i += B.m;
    }
  Factor b(std::move(M));
  f.h = b.r;
  for (auto &x : f.term) {
    for (auto &[w, B] : x)
      B = select_cols(B, b.cols);
    compact(x);
  }
}
vector<Poly> timesScalar(const Family &a, const Part &s, const Part &t, int lo,
                         int hi) {
  int k = degree(t) - degree(s);
  assert(k >= 2 && !(k % 2) && horizontal(s, t));
  vector<Poly> v(hi + 1);
  for (int j = 0; j < int(a.term.size()); j++) {
    auto &x = a.term[j];
    if (x.empty())
      continue;
    for (int r = max(0, lo - j); r <= min(k, hi - j); r++) {
      if (r == k) {
        assert(k <= 6);
        append(v[j + r], x, {s, 0}, {t, 0}, k * 6 + 5, 1);
      } else {
        Loop op(s, k, 0, k - r, x);
        auto z = op.get(t);
        assert(z.size() == 1);
        polyadd(v[j + r], z[0], 1);
      }
    }
  }
  for (auto &x : v)
    compact(x);
  return v;
}
map<Key, Family> scalars;
int flowcap = 6;
const Family &scalar(const Part &t, int k) {
  int d = degree(t);
  if (k > d && d)
    k = d;
  auto [it, add] = scalars.try_emplace({t, k});
  auto &h = it->second;
  if (!add)
    return h;
  if (t.empty()) {
    h.h = 1;
    h.term = {Poly{{"", eye(1)}}};
    return h;
  }
  vector<vector<Poly>> table;
  for (int m = k; m <= t[0]; m += 2) {
    for (auto &q : remove_boxes(t, m)) {
      if (q.size() && q[0] < m)
        continue;
      auto &f = scalar(q, m);
      if (f.h)
        table.push_back(timesScalar(f, q, t, 0, min(d, flowcap)));
    }
  }
  combine(h, table);
  return h;
}
