#pragma once
#include "insert.hpp"
using Srcs = map<int, vector<Part>>;
const Srcs &parents_of(const Part &t, int q, int limit) {
  static map<tuple<Part, int, int>, Srcs> cache;
  auto [it, added] = cache.try_emplace({t, q, limit});
  auto &out = it->second;
  if (!added)
    return out;
  for (int k = 2; k <= limit && k <= width(t, 0) && k + q <= degree(t);
       k += 2) {
    set<Part> tmp;
    Part v = t;
    auto rec = [&](auto &&self, int i, int m) -> void {
      if (!m) {
        auto l = v;
        while (l.size() && !l.back())
          l.pop_back();
        for (auto &s : remove_boxes(l, k))
          tmp.insert(s);
        return;
      }
      if (i < m - 1)
        return;
      self(self, i - 1, m);
      if (v[i] > width(v, i + 1)) {
        --v[i];
        self(self, i - 1, m - 1);
        ++v[i];
      }
    };
    rec(rec, len(t) - 1, q);
    for (auto &s : tmp)
      if (hook(s, t, q).n())
        out[k].push_back(s);
  }
  return out;
}
Words layout(const Poly &x) {
  Words z;
  int i = 0;
  for (auto &[w, M] : x) {
    z[w] = {i, M.m};
    i += M.m;
  }
  return z;
}
