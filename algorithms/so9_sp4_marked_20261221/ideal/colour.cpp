#include "paths.cpp"
Shape edge(const Shape &s, const Shape &t) {
  assert(group(s) && group(t) && inside(s, t) && degree(s) + 2 == degree(t));
  Shape v;
  for (int j = 0; j < len(t); j++)
    v += Shape(t[j] - width(s, j), char(j));
  assert(len(v) == 2 && ((v[0] == v[1]) == sp));
  return v;
}
const vector<Shape> &remedge(const Shape &t) {
  static map<Shape, vector<Shape>> memo;
  auto [r, added] = memo.try_emplace(t);
  if (added) {
    assert(group(t));
    for (auto &s : back(t, 2, !sp))
      if (group(s))
        r->second.push_back(s);
  }
  return r->second;
}
const vector<Shape> &add(const Shape &s) {
  static map<Shape, vector<Shape>> memo;
  auto [r, added] = memo.try_emplace(s);
  if (added) {
    assert(group(s));
    for (int j = 0; j <= len(s); j += sp ? 1 : 2) {
      if (j && s[j - 1] == width(s, j))
        continue;
      Shape t = s;
      if (j == len(t))
        t += Shape(sp ? 1 : 2, char(0));
      t[j] += sp ? 2 : 1;
      if (!sp)
        t[j + 1]++;
      r->second.push_back(t);
    }
  }
  return r->second;
}
int lineweight(const Shape &s, const Shape &p) {
  int z = 1;
  Shape v = s;
  for (int j : p) {
    int a = width(v, j) - j;
    for (int i = 0; i < len(v); i++)
      for (int l = 0; l < v[i]; l++) {
        int d = a - l + i;
        if (abs(d) > 1)
          z = centre(z * centre(1 - inv(d)));
      }
    if (j == len(v))
      v += char(0);
    v[j]++;
  }
  return z;
}
struct Rec {
  map<Shape, int> lift, dual;
  int norm;
};
const Rec &canonical(const Shape &t) {
  static map<Shape, Rec> memo;
  auto [it, added] = memo.try_emplace(t);
  auto &r = it->second;
  if (!added)
    return r;
  if (t.empty()) {
    r.norm = 1;
    return r;
  }
  auto &v = remedge(t);
  assert(v.size() >= 1);
  r.lift[v[0]] = 1;
  for (auto &h : v)
    canonical(h);
  for (int j = 1; j < (int)v.size(); j++) {
    auto &a = v[0];
    auto &b = v[j];
    Shape s;
    for (int i = 0; i < min(len(a), len(b)); i++)
      s += char(min(a[i], b[i]));
    auto q = edge(s, a) + edge(a, t), p = edge(s, b) + edge(b, t);
    auto l = reorder(s, {{q, 1}}, {2, 3, 0, 1});
    auto u = reorder(s, {{p, 1}}, {2, 3, 0, 1});
    int A = canonical(a).lift.at(s), B = canonical(b).lift.at(s);
    r.lift[b] = centre(centre((1 - l[q]) * A) * inv(u[q] * B));
  }
  for (int i = 0; i < (int)v.size(); i++)
    for (int j = i + 1; j < (int)v.size(); j++) {
      auto &a = v[i];
      auto &b = v[j];
      Shape s;
      for (int l = 0; l < min(len(a), len(b)); l++)
        s += char(min(a[l], b[l]));
      Line y = {{edge(s, a) + edge(a, t),
                 centre(canonical(a).lift.at(s) * r.lift.at(a))},
                {edge(s, b) + edge(b, t),
                 centre(canonical(b).lift.at(s) * r.lift.at(b))}};
      auto q = reorder(s, y, {2, 3, 0, 1});
      for (auto &[path, k] : q)
        assert(k == y[path]);
    }
  int cnt = 0;
  for (auto &s : v) {
    int x = centre(centre(canonical(s).norm * lineweight(s, edge(s, t))) *
                   r.lift.at(s));
    cnt = centre(cnt + x * r.lift.at(s));
    r.dual[s] = x;
  }
  assert(cnt);
  r.norm = cnt;
  for (auto &s : v) {
    int z = centre(ntab(t) * inv(centre((degree(t) - 1) * ntab(s))));
    r.dual[s] = centre(r.dual[s] * centre(z * inv(cnt)));
  }
  return r;
}
const map<Shape, int> &open_edge(const Shape &s) {
  static map<Shape, map<Shape, int>> memo;
  auto [it, added] = memo.try_emplace(s);
  auto &v = it->second;
  if (added) {
    int h = 0, b = 0;
    for (auto &t : add(s)) {
      auto &e = canonical(t);
      int z = e.lift.at(s), m = e.dual.at(s);
      v[t] = z;
      h = centre(h + z * m);
      int i = edge(s, t)[0];
      b = centre(b + centre(z * m) * (width(s, i) - i));
    }
    if (h != 1 || b != 0)
      cerr << serial(s) << " id " << h << " tr " << b << endl;
    assert(h == 1 && !b);
  }
  return v;
}
using Bundle = map<Shape, Line>;
Bundle insert(const Shape &s, const Step &p, int k) {
  Bundle out;
  auto v = expand(joined(p, sp));
  Shape t = p.back();
  int d = degree(t) - degree(s);
  Vec perm = series(d);
  perm.insert(perm.begin() + 2 * k + 1, {d, d + 1});
  for (auto &[f, h] : open_edge(t)) {
    auto &l = out[f];
    auto q = edge(t, f);
    for (auto &[w, z] : v)
      l[w + q] = centre(z * h);
    l = reorder(s, l, perm);
  }
  return out;
}
// Exchange the two selected endpoints minus the contraction on that pair.
Bundle interact(const Shape &s, const Step &p, int pos) {
  auto t = p.back();
  int d = degree(t) - degree(s);
  assert(d >= 4);
  Vec w;
  for (int i = 0; i < d; i++)
    if (i != 2 * pos + 1 && i != 2 * pos + 3)
      w.push_back(i);
  w.push_back(2 * pos + 1);
  w.push_back(2 * pos + 3);
  auto v = reorder(s, expand(joined(p, sp)), w);
  Bundle z;
  z[t] = swaprow(s, v, d - 2);
  for (auto &[q, k] : v)
    if (k) {
      auto u = q.substr(0, d - 2);
      auto a = finish(s, u);
      if (!group(a))
        continue;
      assert(edge(a, t) == q.substr(d - 2));
      int c = width(a, q[d - 2]) - q[d - 2];
      int ef = centre(canonical(t).dual.at(a) * (sp ? c - 8 : c - 9));
      if (!ef)
        continue;
      for (auto &[b, r] : open_edge(a)) {
        Shape y = u + edge(a, b);
        z[b][y] = centre(z[b][y] - centre(ef * k) * r);
      }
    }
  Vec back(d);
  for (int j = 0; j < d; j++)
    back[w[j]] = j;
  for (auto &[a, f] : z) {
    f = reorder(s, f, back);
    if (a[0] < 10)
      for (auto &[b, r] : f)
        assert(!r);
  }
  return z;
}
