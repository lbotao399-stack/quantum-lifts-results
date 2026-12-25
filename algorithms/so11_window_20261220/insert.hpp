#pragma once
#include "hook.hpp"
using Poly = map<Shape, Mat>;
void polyadd(Poly &z, const Poly &x, int a) {
  if (!(a = centre(a)))
    return;
  for (auto &[w, m] : x) {
    auto [it, add] = z.try_emplace(w, m.m, m.n);
    it->second.view().plus(m, a);
  }
}
void compact(Poly &v) {
  for (auto i = v.begin(); i != v.end();)
    if (!i->second.any())
      i = v.erase(i);
    else
      ++i;
}
Mat pack(const Words &w, const Poly &v, int n) {
  Mat M(dim(w), n);
  for (auto &[q, H] : v) {
    auto &p = w.at(q);
    M.row(p.x, p.n).assign(H);
  }
  return M;
}
Poly unpack(const Words &w, View X) {
  assert(X.m == dim(w));
  Poly v;
  for (auto &[q, p] : w) {
    auto H = X.row(p.x, p.n);
    if (H.any())
      v.try_emplace(q, H);
  }
  return v;
}
void append(Poly &out, const Poly &src, const State &s, const State &t, int i,
            int z) {
  if (!(z = centre(z)))
    return;
  if (toolBytes > (240ull << 20))
    clear_tools();
  for (auto &[w, A] : src) {
    auto q = add_one(w, i);
    auto &b = basis(q, t);
    if (!b.n)
      continue;
    auto &r = expose(q, t, i);
    auto at = r.find(s);
    if (at == r.end())
      continue;
    auto &x = at->second;
    assert(x.n == A.m);
    auto [it, add] = out.try_emplace(q, b.n, A.n);
    Mat &B = it->second;
    int f = odd(i) ? sign(after(w, i)) * z : z;
    if (!x.D.m)
      B.row(x.p, x.n).plus(A, f);
    else
      addmul(B, x.D, A, f);
  }
}
struct Loop {
  Part s;
  int k, q, n, l, b;
  // n=0 for the transgression, otherwise the coefficient at n marked pairs
  // of z endpoints in the morphism from stable traces.
  const Poly &x;
  map<tuple<Part, Part, int, int, int, int, int>, Poly> memo;
  Loop(Part s, int k, int q, int n, const Poly &src)
      : s(s), k(k), q(q), n(n), l(q + max(1, n)), b(q ? 1 : 0), x(src) {
    assert(k >= 2 && !(k % 2) && n <= k);
  }
  const Poly &fill(const Part &u, const State &t, int h, int i, int j, int m) {
    // h factors, initial and final types i,j, m marks remaining in the
    // last group of factors. Each ordinary contraction preserves its group.
    auto [it, ins] = memo.try_emplace({u, t.s, t.j, h, i, j, m});
    auto &out = it->second;
    if (!ins)
      return out;
    int d = degree(t.s) - degree(s), c = degree(t.s) - degree(u);
    if (h > d || h < 1 || d > 7 * h || c < m || c > h ||
        h - c > (l - (q ? 1 + q : 0)))
      return out;
    if (!n && c != h && q)
      return out;
    for (int a = 0; a <= 1; a++)
      for (int r = 1; r <= min(7, d - h + 1); r++)
        for (int z = 0; z <= m; z++) {
          if (m - z > h - 1 || c - z > h - 1 || (!n && q && z != 1))
            continue;
          for (auto &[v, w, f] : branch(s, u, t.s, r - z, z)) {
            int zm = centre((z ? r : 1) * f);
            if (!zm)
              continue;
            for (auto &[letter, scale] : terminal[r][a][j]) {
              if (h == 1) {
                if (i != a || v != s || w != s || m != z || t.j != J(letter))
                  continue;
                append(out, x, {s, 0}, t, letter, centre(-zm * scale));
                continue;
              }
              for (int p = 0; p <= 1; p++) {
                int g = spinfactor[p][J(letter)][t.j];
                if (!g)
                  continue;
                int coefficient = centre(centre(zm * scale) * g);
                State prev{v, p};
                if (n && !a)
                  append(out, fill(w, prev, h - 1, i, 0, m - z), prev, t,
                         letter, coefficient);
                if ((!n || q) && m == z && c - z >= b)
                  append(out, fill(w, prev, h - 1, i, 1 - a, b), prev, t,
                         letter, coefficient);
              }
            }
          }
        }
    compact(out);
    return out;
  }
  int multiplier() const {
    // The trace of the scalar 2 by 2 kernel is -2. The initial
    // virtual contraction with epsilon contributes the second minus.
    if (!q)
      return centre(2 * k * inv(max(1, n)));
    int v = 2;
    if (n) {
      v *= sign(q);
      for (int j = 1; j < n; j++)
        v = centre(centre(v * j) * inv(j + q + 1));
    }
    return v;
  }
  vector<Poly> get(const Part &t) {
    assert(degree(t) - degree(s) == k + q);
    auto &c = hook(s, t, q);
    vector<Poly> out(c.n());
    if (!c.n() || x.empty())
      return out;
    int y = multiplier();
    for (int r = 0; r < int(c.u.size()); r++) {
      auto &u = c.u[r];
      for (int i = 0; i <= (n ? 0 : 1); i++) {
        auto &h = fill(u, {t, 0}, l, i, n ? 0 : 1 - i, b);
        for (int j = 0; j < c.n(); j++)
          polyadd(out[j], h, sign(q * i) * y * c.E[r][j]);
      }
    }
    for (auto &a : out)
      compact(a);
    return out;
  }
};
