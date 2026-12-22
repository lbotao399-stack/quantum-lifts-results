#pragma once
#include "paths2.hpp"
struct Chan {
  Part u;
  int i, j;
};
vector<Chan> listChannels(Part s, Part t, int k) {
  vector<Chan> out;
  for (auto &[l, S] : parents_of(t, 1, 6)) {
    if (degree(t) - degree(s) != k + l + 2)
      continue;
    for (auto &u : S)
      if (inside(s, u))
        for (int i = 0; i < hook(s, u, 1).n(); i++)
          for (int j = 0; j < hook(u, t, 1).n(); j++)
            out.push_back({u, i, j});
  }
  return out;
}
LinesV unpair(Part s, Part t, Chan x) {
  LinesV v;
  for (auto &[p, f] : unpackhook(s, x.u, x.i))
    for (auto &[q, g] : unpackhook(x.u, t, x.j))
      inc(v[p + q], f * g);
  return v;
}
int getpair(Part s, Part t, Chan x, const LinesV &v) {
  int m = degree(x.u) - degree(s);
  map<Shape, LinesV> a;
  for (auto &[p, f] : v)
    if (f) {
      auto r = s;
      r.resize(len(t));
      for (int z = 0; z < m; z++)
        r[p[z]]++;
      while (r.size() && !r.back())
        r.pop_back();
      if (r == x.u)
        inc(a[p.substr(0, m)][p.substr(m)], f);
    }
  LinesV y;
  for (auto &[p, g] : a)
    y[p] = packhook(x.u, t, 1, x.j, g);
  return packhook(s, x.u, 1, x.i, y);
}
// Factor two occurrences of the odd hook, first by Young branching then by
// exchanging the packets.
Mat flip(Part s, Part t, int k, int l) {
  auto a = listChannels(s, t, k), b = listChannels(s, t, l);
  assert(a.size() == b.size());
  int n = a.size();
  Mat M(n, n);
  for (int j = 0; j < n; j++) {
    auto v = unpair(s, t, a[j]);
    for (int i = 0; i < n; i++)
      assert(getpair(s, t, a[i], v) == int(i == j));
    for (int i = 0; i <= l; i++)
      for (int z = k + i; z >= i; z--)
        v = moveone(s, std::move(v), z);
    LinesV r = v;
    for (int i = 0; i < n; i++) {
      int h = M[i][j] = getpair(s, t, b[i], v);
      if (h)
        for (auto &[p, f] : unpair(s, t, b[i]))
          inc(r[p], -h * f);
    }
    for (auto &[p, h] : r)
      assert(!h);
  }
  return M;
}
