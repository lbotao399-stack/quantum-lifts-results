#pragma once
#include "transpose.hpp"
struct ReverseProduct : Loop {
  using Loop::Loop;
  struct Node {
    State at;
    set<Shape> support;
    map<int, map<Node *, int>> links;
    Poly adj;
  };
  Node root;
  vector<map<tuple<Part, Part, int, int, int>, Node>> levels;
  void connect(Node &target, Node &child, int i, int z) {
    if (!z || child.support.empty())
      return;
    auto &a = target.links[i][&child];
    a = centre(a + z);
    for (auto &w : child.support) {
      Shape q = add_one(w, i);
      if (target.support.count(q) || !basis(q, target.at).n)
        continue;
      target.support.insert(q);
    }
  }
  Node &build(const Part &u, const State &t, int h, int j, int m) {
    auto [it, fresh] = levels[h].try_emplace({u, t.s, t.j, j, m});
    Node &out = it->second;
    if (!fresh)
      return out;
    out.at = t;
    int d = degree(t.s) - degree(s), c = degree(t.s) - degree(u);
    if (h > d || h < 1 || d > 9 * h || c < m || c > h || h - c > l - 2)
      return out;
    for (int a = 0; a <= 1; a++)
      for (int r = 1; r <= min(9, d - h + 1); r++)
        for (int z = 0; z <= m; z++) {
          if (m - z > h - 1 || c - z > h - 1)
            continue;
          for (auto &[v, w, f] : branch(s, u, t.s, r - z, z)) {
            int zm = centre((z ? r : 1) * f);
            if (!zm)
              continue;
            for (auto &[letter, sc] : terminal[r][a][j]) {
              if (h == 1) {
                if (a || v != s || w != s || m != z || t.j != J(letter))
                  continue;
                connect(out, root, letter, centre(-zm * sc));
                continue;
              }
              for (int p = 0; p <= 1; p++) {
                int g = spinfactor[p][J(letter)][t.j];
                if (!g)
                  continue;
                int co = centre(centre(zm * sc) * g);
                if (!a)
                  connect(out, build(w, {v, p}, h - 1, 0, m - z), letter, co);
                if (m == z && c - z >= b)
                  connect(out, build(w, {v, p}, h - 1, 1 - a, b), letter, co);
              }
            }
          }
        }
    return out;
  }
  void push(Node &v) {
    for (auto &[w, L] : v.adj) {
      if (!L.any())
        continue;
      for (auto &[i, edges] : v.links) {
        if (w.find(char(i)) == string::npos)
          continue;
        auto a = remove_one(w, i);
        Gains part;
        bool fresh = true;
        for (auto &[u, f] : edges) {
          if (!f || !u->support.count(a))
            continue;
          if (fresh) {
            if (toolBytes > (500ull << 20))
              clear_tools();
            part = peel(w, v.at, i, L);
            fresh = false;
          }
          auto it = part.find(u->at);
          if (it == part.end())
            continue;
          auto &X = it->second;
          auto [where, ins] = u->adj.try_emplace(a, X.m, X.n);
          where->second.view().plus(X, odd(i) ? sign(after(a, i)) * f : f);
        }
      }
    }
    v.adj.clear();
  }
  void all(Projected &p, View dst) {
    assert(q == 1 && n >= 1 && l == n + 1);
    root.at = {s, 0};
    for (auto &[w, M] : x)
      root.support.insert(w);
    levels.resize(l + 1);
    const auto &c = hook(s, p.t, 1);
    int h = p.g.L.m, width = x.begin()->second.n;
    assert(dst.n == width * c.n() && dst.m == h);
    for (int r = 0; r < c.u.size(); r++) {
      Node &v = build(c.u[r], {p.t, 0}, l, 0, b);
      for (auto &[w, z] : p.g.w)
        if (v.support.count(w)) {
          auto [it, fresh] = v.adj.try_emplace(w, h * c.n(), z.n);
          for (int i = 0; i < c.n(); i++)
            it->second.row(h * i, h).plus(p.g.L.col(z.x, z.n),
                                          centre(multiplier() * c.E[r][i]));
        }
    }
    for (int i = l; i >= 1; i--) {
      for (auto &[key, v] : levels[i])
        push(v);
      if (getenv("LOGREV"))
        cout << "reverse " << i << " " << levels[i].size() << " " << now()
             << " " << resident() << endl;
    }
    for (auto &[w, L] : root.adj) {
      auto &a = x.at(w);
      for (int i = 0; i < c.n(); i++)
        addmul(dst.col(i * width, width), L.row(i * h, h), a, 1);
    }
  }
};
