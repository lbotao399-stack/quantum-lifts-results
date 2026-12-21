#include "angular.hpp"
#include <fstream>
#include <iostream>
#include <sstream>
using Line = map<Shape, int>;
using Step = vector<Shape>;
using Letters = vector<Step>;
using Labelled = map<Shape, Letters>;
Shape shape(Shape s) {
  for (auto &c : s)
    c -= 'A' - 1;
  return s;
}
bool sp;
bool group(const Shape &t) {
  if (sp) {
    for (int i : t)
      if (i % 2)
        return false;
  } else {
    for (int i = 0; i < len(t); i += 2)
      if (t[i] != width(t, i + 1))
        return false;
  }
  return true;
}
map<Shape, int> id;
vector<Shape> verts;
map<int, vector<Shape>> last;
bool sub(const Shape &s, const Shape &t, bool anti) {
  return anti ? vertical(s, t) : horizontal(s, t);
}
vector<Shape> back(const Shape &t, int h, bool anti) {
  vector<Shape> out;
  auto go = [&](auto &&self, Shape u, int i, int n) -> void {
    if (!n) {
      if (sub(u, t, anti))
        out.push_back(u);
      return;
    }
    for (int j : corners(u))
      if (j <= i)
        self(self, drop(u, j), j - anti, n - 1);
  };
  go(go, t, len(t), h);
  return out;
}
template <class F>
void grow2(const Shape &s, const Shape &t, bool anti, F consume) {
  if (!inside(s, t))
    return;
  for (auto &a : grow(s, t, 1))
    for (auto &b : grow(a, t, 1))
      if (sub(s, b, anti)) {
        if (which(s, a) > which(a, b))
          continue;
        consume(b);
      }
}
Shape finish(Shape s, const Shape &path) {
  for (int j : path) {
    assert(j <= len(s));
    if (j == len(s))
      s += char(0);
    s[j]++;
    assert(!j || s[j - 1] >= s[j]);
  }
  return s;
}
void readin(string file) {
  ifstream f(file);
  string mode, t, c;
  int k, y, w;
  assert(f >> mode >> k);
  sp = (mode == "C");
  while (k--) {
    assert(f >> y >> w);
    while (w--) {
      assert(f >> t);
      last[y].push_back(shape(t));
    }
  }
  vector<tuple<Shape, Shape, int>> z{{{}, {}, 1}};
  set<Shape> a{{}};
  while (f >> t >> c >> k) {
    z.push_back({shape(t), shape(c), k});
    a.insert(shape(c));
  }
  for (auto &v : a) {
    id[v] = verts.size();
    verts.push_back(v);
  }
  nodes.resize(a.size());
  for (auto &[t, c, n] : z) {
    auto &m = info[t].mult;
    if (m.empty())
      m.resize(a.size());
    assert(!m[id.at(c)]);
    m[id.at(c)] = n;
  }
  for (auto &[c, i] : id) {
    for (auto &s : back(c, 2, sp))
      if (id.count(s)) {
        nodes[i].incoming.push_back({id.at(s), 0});
        nodes[id.at(s)].step.push_back({i, 0});
      }
  }
  cout << "vertices " << id.size() << " labels " << z.size() << " types "
       << info.size() << endl;
}
Strip joined(const Step &p, bool anti) {
  Strip z{{{}, {1, 1}}};
  for (int i = 1; i < (int)p.size(); i++) {
    Strip v;
    for (auto &[a, b] : z)
      for (auto &[c, d] : strip(p[i - 1], p[i], anti))
        v[a + c] = {centre(b.first * d.first), centre(b.second * d.second)};
    z.swap(v);
  }
  return z;
}
Line expand(const Strip &s) {
  Line a;
  for (auto &[v, c] : s)
    a[v] = c.first;
  return a;
}
Line swaprow(const Shape &s, const Line &v, int k) {
  Line w;
  for (auto &[p, x] : v)
    if (x) {
      int i = p[k], j = p[k + 1],
          d = width(s, j) - j - width(s, i) + i + (i == j);
      for (int r = 0; r < k; r++)
        d += (p[r] == j) - (p[r] == i);
      int q = inv(d);
      w[p] = centre(w[p] + x * q);
      if (abs(d) > 1) {
        Shape b = p;
        swap(b[k], b[k + 1]);
        w[b] = centre(w[b] + (1 - q) * x);
      }
    }
  return w;
}
Line reorder(const Shape &s, Line v, Vec order) {
  Vec z = series(order.size());
  for (int i = 0; i < (int)order.size(); i++) {
    int x = find(z.begin(), z.end(), order[i]) - z.begin();
    assert(x >= i && x < (int)order.size());
    while (x > i) {
      v = swaprow(s, v, x - 1);
      swap(z[x], z[x - 1]);
      x--;
    }
  }
  return v;
}
const Local &paircol(int a, int c) {
  static map<Pair, Local> memo;
  auto [it, fresh] = memo.try_emplace({a, c});
  auto &r = it->second;
  if (!fresh)
    return r;
  auto &s = verts[a];
  auto &t = verts[c];
  vector<Strip> lines;
  grow2(s, t, sp, [&](Shape u) {
    if (!sub(u, t, sp))
      return;
    r.steps.emplace_back(id.count(u) ? id.at(u) : -1, 0, 0);
    lines.push_back(lift(s, u, t, sp, sp));
  });
  int n = lines.size();
  r.T = Mat(n, n);
  for (int i = 0; i < n; i++) {
    auto x = move_blocks(s, lines[i], 2, 2);
    for (int j = 0; j < n; j++)
      r.T[j][i] = coeff(x, lines[j], true);
  }
  assert(mm(r.T, r.T).view().isId());
  return r;
}
#include "open.hpp"
