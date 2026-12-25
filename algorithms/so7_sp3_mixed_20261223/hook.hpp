#include "append.hpp"
#include "scalar.hpp"
// Add one singleton and one exterior pair, with the given intermediate shape.
// The new split packet comes before the old double in exterior order.
const Kernel &hookSlots(const Step &p, const Shape &m, const Shape &T) {
  static map<tuple<Step, Shape, Shape>, Kernel> memo;
  auto [it, fresh] = memo.try_emplace({p, m, T});
  auto &r = it->second;
  auto &s = p.front();
  auto &t = p.back();
  if (!fresh)
    return r;
  int d = degree(t) - degree(s);
  assert(d == 0 || d == 2);
  auto v = p;
  v.push_back(m);
  v.push_back(T);
  auto in = expand(joined(v, true));
  Vec ord = {d, d + 1, d + 2};
  for (int i = 0; i < d; i++)
    ord.push_back(i);
  auto z = reorder(s, in, ord);
  for (auto &[a, k] : z)
    if (k) {
      Step line{s};
      int h = k;
      for (int i = 0; i < d + 3;) {
        auto w = a.substr(i, i == 0 ? 1 : 2);
        auto v = finish(line.back(), w);
        if (!vertical(line.back(), v)) {
          h = 0;
          break;
        }
        h = centre(h * strip(line.back(), v, true).at(w).second);
        line.push_back(v);
        i += len(w);
      }
      if (h)
        r[line] = centre(r[line] + h);
    }
  return r;
}
Mat hook(const Space &X, const Space &Y, View a, const Shape &m) {
  int k = degree(X.t) - X.y;
  assert((k == 0 || k == 1) && a.m == X.n && Y.y == X.y + 2);
  auto w = Shape(k, 2);
  auto &to = Y.places.at(Shape(k + 1, 2));
  map<Combo, Mat> raw;
  for (auto &[key, f] : X.places.at(w)) {
    auto &[p, u] = key;
    auto b = readBlock(f, a);
    if (!b.any())
      continue;
    for (auto &[q, g] : hookSlots(p, m, Y.t))
      if (g)
        for (auto &[v, h] : extraColour(u))
          if (h) {
            Combo finish{{q.begin() + 1, q.end()}, {v.begin() + 1, v.end()}};
            auto dst = to.find(finish);
            if (dst == to.end() || !id.count(v[1]) || !info.count(q[1]) ||
                !dim(q[1], id.at(v[1])))
              continue;
            auto [it, fresh] = raw.try_emplace(finish, dst->second.n, a.n);
            Mat z = pushed(q, v, 1);
            addmul(it->second, z, b, centre(g * h));
          }
  }
  if (k) {
    // exterior projector on the two equal doubles
    map<Combo, Mat> odd;
    for (auto &[key, f] : to) {
      auto &[p, u] = key;
      auto &v = odd.try_emplace(key, f.n, a.n).first->second;
      if (raw.count(key))
        v.view().plus(raw.at(key), inv(2));
      for (auto &[src, b] : raw) {
        auto &[q, r] = src;
        if (q.front() != p.front() || r.front() != u.front() ||
            r.back() != u.back())
          continue;
        int t = centre(change(q, p, true) * change(r, u, sp));
        if (t)
          v.view().plus(b, -centre(t * inv(2)));
      }
    }
    raw.swap(odd);
  }
  return reduceOutput(Y, raw, a.n);
}
map<Step, int> hookFirst(const Shape &c, const Shape &m, const Shape &t,
                         const Shape &T) {
  Line start;
  for (auto &[v, g] : joined({c, m, t}, true))
    for (auto &[u, h] : strip(t, T, false))
      start[v + u] = centre(g.first * h.first);
  auto rev = reorder(c, start, {3, 4, 0, 1, 2});
  map<Step, int> out;
  for (auto &[w, g] : rev)
    if (g) {
      auto s = finish(c, w.substr(0, 2)), h = finish(s, w.substr(2, 1));
      if (!horizontal(c, s) || !vertical(h, T))
        continue;
      int v = centre(g * strip(c, s, false).at(w.substr(0, 2)).second);
      auto &z = out[{s, h}];
      z = centre(z + v * strip(h, T, true).at(w.substr(3, 2)).second);
    }
  return out;
}
