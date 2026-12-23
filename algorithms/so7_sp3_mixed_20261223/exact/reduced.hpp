// Replacement preserving the excess on a pair of doubles or on a triple.
// Separate the five kinds of terms to test their relative signs by Q0.
const Kernel &expand3(const Step &u, int where, int mode) {
  static map<tuple<Step, int, int>, Kernel> memo;
  auto [it, fresh] = memo.try_emplace({u, where, mode});
  auto &r = it->second;
  if (!fresh)
    return r;
  auto v = expand(joined(u, sp));
  auto &s = u.front(), &t = u.back();
  int d = degree(t) - degree(s);
  Bundle parts;
  for (auto &[b, g] : open_edge(t))
    for (auto &[c, h] : open_edge(b))
      for (auto &[a, k] : v)
        parts[c][a + edge(t, b) + edge(b, c)] = centre(centre(g * h) * k);
  Vec base{0, d, d + 1, d + 2, d + 3, 1};
  Vec perm;
  for (int k : {0, 1})
    for (int i = 0; i < 3; i++)
      if (((i == where) ^ (mode == 4)) == k)
        for (int j : {0, 1})
          perm.push_back(base[2 * i + j]);
  for (int h = 2; h < d; h++)
    perm.push_back(h);
  for (auto &[c, line] : parts)
    line = reorder(s, line, perm);
  return r = collect_colour(s, parts);
}
Q expSlot(const Step &p, const Step &q, const Shape &mid, int mode) {
  static map<tuple<Step, Step, Shape, int>, Q> memo;
  auto [it, fresh] = memo.try_emplace({p, q, mid, mode});
  auto &ans = it->second;
  if (!fresh)
    return ans;
  auto &s = p.front();
  int n = degree(p.back()) - degree(s);
  Vec order = series(n);
  rotate(order.begin(), order.begin() + 1, order.end());
  Line rem;
  for (auto &[a, b] : reorder(s, expand(joined(p, true)), order))
    if (b) {
      Shape t = a.substr(0, n - 1);
      if (finish(s, t) != mid)
        continue;
      for (auto &[h, z] : strip(mid, q.back(), false))
        rem[t + h] = centre(b * z.first);
    }
  order = {n - 1, n, n + 1};
  for (int i = 0; i < n - 1; ++i)
    order.push_back(i);
  if (mode == 4)
    order = {2, 3, 0, 4, 1};
  return ans = coeff(reorder(s, rem, order), joined(q, true), false);
}
Mat varyFixed(const Space &X, const Space &Y, View x, Shape mid, int mode) {
  // 0 single at 22, 1 single at 3, 2 double, 3 triple to triple, 4 triple to 22
  int l = mode < 2;
  int m = l ? 3 : (mode == 4 ? 1 : 2);
  Shape w = mode == 0 || mode == 2 ? Shape(2, 2) : Shape(1, 3);
  Shape f = mode == 4 ? Shape(2, 2) : w;
  Raw raw;
  auto a = groupby(X, w, l);
  const auto &tb = Y.places.at(f);
  map<Shape, set<Step>> children;
  set<Step> starts;
  for (auto &[h, k] : tb)
    starts.insert(h.first);
  for (auto &h : starts)
    for (auto q : tracts(h.front(), Shape(m, 1), true)) {
      q.insert(q.end(), h.begin() + 1, h.end());
      children[q.front()].insert(q);
    }
  for (auto &[key, I] : a)
    if (children.count(key.first)) {
      auto &O = children.at(key.first);
      map<Combo, Mat> memo;
      for (auto &[p, B] : I)
        for (auto &[u, g] : B) {
          auto z = readBlock(*g, x);
          if (!z.any())
            continue;
          if (l)
            z = mm(pulled(p, u, l), z);
          for (auto &q : O) {
            Q h = expSlot(p, q, mid, mode);
            if (!h)
              continue;
            for (int pos = l ? 2 : 0; pos <= 2; pos++)
              for (auto &[v, k] : expand3(u, pos, mode)) {
                Combo dst{{q.begin() + m, q.end()}, {v.begin() + m, v.end()}};
                auto jt = tb.find(dst);
                if (jt == tb.end())
                  continue;
                bool ok = true;
                for (int i = 0; i < m; i++)
                  if (!id.count(v[i]) || !info.count(q[i]) ||
                      !dim(q[i], id.at(v[i])))
                    ok = false;
                if (!ok)
                  continue;
                auto &Z = memo[{q, v}];
                if (!Z.m)
                  Z = pushed(q, v, m);
                auto &out =
                    raw.try_emplace(dst, jt->second.n, x.n).first->second;
                addmul(out, Z, z, centre(k * h));
              }
          }
        }
    }
  if (f.size() == 2)
    sym2(Y, raw, x.n);
  return reduceOutput(Y, raw, x.n);
}
