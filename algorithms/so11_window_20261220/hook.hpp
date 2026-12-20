#pragma once
#include "disk.hpp"
int spinfactor[2][2][2];
vector<Pair> terminal[8][2][2];
void readloop() {
  ifstream in("loop" + to_string(P));
  int i, j, h, x;
  in >> i;
  assert(i == 2);
  while (in >> i && i >= 0) {
    in >> j >> h >> x;
    spinfactor[i][j][h] = centre(x);
  }
  while (in >> i && i >= 0) {
    in >> j >> h;
    int k;
    in >> k >> x;
    terminal[i][j][h].emplace_back(k, centre(x));
  }
  assert(in);
}
int hs(const Part &s, const Part &u, const Part &t) {
  assert(horizontal(s, t) && inside(s, u) && inside(u, t));
  if (s == u || t == u)
    return 1;
  int i = degree(u) - degree(s), j = degree(t) - degree(u);
  auto key = make_tuple(s, t, -i, -j);
  auto [it, add] = splits.try_emplace(key);
  if (add) {
    for (auto &[w, v] : strip(s, t, false)) {
      Shape r = s;
      r.resize(len(t));
      for (int m = 0; m < i; m++)
        ++r[int(w[m])];
      while (!r.empty() && !r.back())
        r.pop_back();
      auto &k = it->second[r];
      k = {centre(k.first + v.first), 1};
    }
  }
  return it->second.at(u).first;
}
vector<Part> remove_boxes_from_vertical(const Part &s, const Part &t, int k) {
  vector<Part> r;

  auto y = t;
  auto scan = [&](auto &&self, int i, int n) -> void {
    if (!n) {
      auto z = y;
      while (!z.empty() && !z.back())
        z.pop_back();
      if (horizontal(s, z))
        r.push_back(std::move(z));
      return;
    }
    if (i < n - 1)
      return;
    self(self, i - 1, n);
    if (y[i] > width(y, i + 1) && y[i] > width(s, i)) {
      y[i]--;
      self(self, i - 1, n - 1);
      y[i]++;
    }
  };
  scan(scan, len(t) - 1, degree(t) - degree(s) - k);
  return r;
}
struct Hook {
  // S^(k-1) V times Lambda^(q+1) V, restrict to the (k,1^q) summand.
  vector<Part> u;
  Mat E, D;
  int n() const { return E.n; }
};
const Hook &hook(const Part &s, const Part &t, int q) {
  static map<tuple<Part, Part, int>, Hook> all;
  auto [it, add] = all.try_emplace({s, t, q});
  auto &g = it->second;
  if (!add || !inside(s, t))
    return g;
  int k = degree(t) - degree(s) - q;
  assert(k >= 2 && !(k % 2));
  if (!q) {
    if (horizontal(s, t)) {
      g.u.emplace_back(t);
      g.E = g.D = eye(1);
    }
    return g;
  }
  for (auto &r : remove_boxes_from_vertical(s, t, k - 1))
    g.u.push_back(r);
  auto a = remove_boxes_from_vertical(s, t, k);
  Mat X(g.u.size(), a.size()), Y(a.size(), g.u.size());
  for (int i = 0; i < X.m; i++)
    for (int j = 0; j < X.n; j++) {
      auto &u = g.u[i];
      auto &w = a[j];
      if (!inside(u, w))
        continue;
      auto [e, d] = split(u, t, 1, q).at(w);
      X[i][j] = centre(hs(s, u, w) * d);
      Y[j][i] = e;
    }
  if (!X.m || !X.n) {
    g.E = Mat(X.m, 0);
    g.D = Mat(0, X.m);
    return g;
  }
  auto M = mm(X, Y);
  Factor f{Mat(M)};
  if (!f.r) {
    g.E = Mat(X.m, 0);
    g.D = Mat(0, X.m);
    return g;
  }
  g.E = select_cols(M, f.cols);
  f.rows.resize(f.r);
  g.D = mm(invert(select_rows(g.E, f.rows)), select_rows(M, f.rows));
  // Correct for the scalar of the two successive symmetrizations.
  auto W = mm(g.D, g.E);
  assert(W[0][0]);
  g.D = scale(std::move(g.D), inv(W[0][0]));
  assert(mm(g.D, g.E).view().isId());
  assert(mm(g.E, mm(g.D, X)).buf == X.buf && mm(mm(Y, g.E), g.D).buf == Y.buf);
  return g;
}
// Last factor, h horizontal single slots and j=0 or 1 marked slot.
struct Addition {
  Part t, u;
  int f;
};
const vector<Addition> &branch(const Part &s, const Part &u, const Part &t,
                               int h, int j) {
  static map<tuple<Part, Part, Part, int, int>, vector<Addition>> memo;
  auto [it, add] = memo.try_emplace({s, u, t, h, j});
  auto &out = it->second;
  if (!add)
    return out;
  assert(horizontal(s, u) && vertical(u, t));
  int q = degree(t) - degree(u) - j;
  if (q < 0 || h > degree(u) - degree(s))
    return out;

  map<pair<Part, Part>, int> z;
  for (auto &a : remove_boxes(u, h)) {
    if (!inside(s, a))
      continue;
    int x = hs(s, a, u);
    for (auto &[w, p] : split(u, t, q, j)) {
      int y = centre(x * p.first);
      if (!y)
        continue;
      if (!h || !q) {
        const Part &b = !h ? w : a;
        if (horizontal(b, t))
          z[{b, a}] = centre(z[{b, a}] + y);
        continue;
      }
      auto v = move_blocks(a, lift(a, u, w, false, true), h, q);
      for (auto &b : grow(a, w, q)) {
        if (!horizontal(b, t))
          continue;
        int f = coeff(v, lift(a, b, w, true, false), false);
        auto &r = z[{b, a}];
        r = centre(r + y * f);
      }
    }
  }
  for (auto &[key, v] : z)
    if (v)
      out.push_back({key.first, key.second, v});
  return out;
}
