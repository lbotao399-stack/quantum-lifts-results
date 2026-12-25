#pragma once
#include "deform.hpp"
// Evaluate an insertion by applying its transpose to the desired functionals.
// L contains the functionals on a word with last factor j.
using Gains = map<State, Mat>;
Gains peel(const Shape &w, const State &t, int i, View L) {
  Gains out;
  if (!L.any())
    return out;
  int j = w.back();
  auto &b = basis(w, t);
  assert(L.n == b.n);
  if (i == j) {
    for (auto &[s, z] : b.ranges) {
      auto x = b.D.m ? mm(L, b.D.col(z.x, z.n)) : Mat(L.col(z.x, z.n));
      if (x.any())
        out.emplace(s, std::move(x));
    }
    return out;
  }
  auto q = remove_one(w, j), v = remove_one(w, i);
  for (auto &[u, z] : b.ranges) {
    auto Y = b.D.m ? mm(L, b.D.col(z.x, z.n)) : Mat(L.col(z.x, z.n));
    auto X = peel(q, u, i, Y);
    for (auto &r : parents(t, i)) {
      auto &d = basis(v, r);
      if (!d.n)
        continue;
      for (auto &[s, M] : X) {
        auto k = d.ranges.find(s);
        if (k == d.ranges.end())
          continue;
        auto h = sw(s, r, t, u, j, i);
        if (!h)
          continue;
        auto a = k->second;
        auto [it, ins] = out.try_emplace(r, L.m, d.n);
        if (!d.E.m)
          it->second.col(a.x, a.n).plus(M, h);
        else
          addmul(it->second, M, d.E.row(a.x, a.n), h);
      }
    }
  }
  return out;
}
struct Projected {
  Part t;
  Plane &g;
  map<pair<Shape, int>, Gains> last;
  map<tuple<Shape, int, State, int>, Gains> two;
  Projected(const Part &t, Plane &g) : t(t), g(g) {}
  const Mat *get(const Shape &w, const State &r, const State &mid, int a,
                 int b) {
    auto v = add_one(w, a), u = add_one(v, b);
    auto pos = g.w.find(u);
    if (pos == g.w.end())
      return nullptr;
    auto [it, ad] = two.try_emplace({u, b, mid, a});
    if (ad) {
      auto [j, add] = last.try_emplace({u, b});
      if (add) {
        auto y = pos->second;
        j->second = peel(u, {t, 0}, b, g.L.col(y.x, y.n));
      }
      if (j->second.count(mid))
        it->second = peel(v, mid, a, j->second.at(mid));
    }
    auto ix = it->second.find(r);
    return ix == it->second.end() ? nullptr : &ix->second;
  }
  void add(View Y, const Poly &X, const State &r, const State &mid, int a,
           int b, int z) {
    if (!(z = centre(z)))
      return;
    for (auto &[w, V] : X) {
      auto M = get(w, r, mid, a, b);
      if (!M)
        continue;
      int h = z * sign(odd(a) * after(w, a) +
                       odd(b) * (after(w, b) + odd(a) * (a > b)));
      addmul(Y, *M, V, h);
    }
  }
  void loop(View Y, const Part &s, int l, const Poly &x, int factor) {
    auto &c = hook(s, t, 1);
    for (int r = 0; r < int(c.u.size()); r++) {
      auto &u = c.u[r];
      int z = centre(-2 * factor * c.E[r][l]);
      if (!z)
        continue;
      int k = degree(t) - degree(s);
      for (int m = 1; m < k; m++)
        for (auto &[v, w, f] : branch(s, u, t, m - 1, 1)) {
          if (!horizontal(s, v))
            continue;
          int h = centre(z * f * m * (k - m));
          for (int i = 0; i < 2; i++)
            for (int j = 0; j < 2; j++)
              for (auto &[a, j1] : terminal[k - m][i][1 - j])
                for (auto &[b, j2] : terminal[m][j][1 - i]) {
                  int spin = spinfactor[J(a)][J(b)][0];
                  if (spin)
                    add(Y, x, {s, 0}, {v, J(a)}, a, b,
                        centre(h * sign(i) * j1) * centre(j2 * spin));
                }
        }
    }
  }
  Closed change(View Y, const Part &s, const Part &w, const Poly &X) {
    Closed closed;
    for (auto &[key, v] : takeOne(s, w, X)) {
      auto &[start, i] = key;
      auto &r = start.s;
      int k = widthw(i);
      if (G[i].name == 'L') {
        auto &g = hook(r, t, 1);
        int h = find(g.u.begin(), g.u.end(), w) - g.u.begin();
        assert(h < int(g.u.size()));
        for (int q = 0; q < g.n(); q++)
          polyadd(closed[{r, q}], v, k * g.D[q][h]);
        continue;
      }
      for (auto &rule : insertion[i]) {
        int a = rule.a, b = rule.b;
        int h = rec[1][J(i)][J(a)][J(b)][0][J(i)][J(b)];
        if (!h)
          continue;
        for (auto &[p, base, f] : branch(r, w, t, widthw(b) - 1, 1)) {
          if (horizontal(r, p))
            add(Y, v, start, {p, J(b)}, a, b, centre(h * f) * rule.f);
        }
      }
    }
    for (auto &[a, x] : closed)
      compact(x);
    return closed;
  }
};
