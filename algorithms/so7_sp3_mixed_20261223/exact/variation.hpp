const Kernel &replace3(const Step &u, int where, bool two) {
  using Key = tuple<Step, int, bool>;
  static map<Key, Kernel> memo;
  auto [it, fresh] = memo.try_emplace({u, where, two});
  auto &r = it->second;
  if (!fresh)
    return r;
  auto v = expand(joined(u, sp));
  auto &s = u.front(), &t = u.back();
  int d = degree(t) - degree(s);
  assert(d == 2 || d == 4);
  Bundle parts;
  for (auto &[b, g] : open_edge(t))
    for (auto &[c, h] : open_edge(b))
      for (auto &[a, k] : v)
        parts[c][a + edge(t, b) + edge(b, c)] = centre(centre(g * h) * k);
  Vec base{0, d, d + 1, d + 2, d + 3, 1};
  Vec perm;
  for (int k : {0, 1})
    for (int i = 0; i < 3; i++)
      if (((i == where) ^ two) == k)
        for (int j : {0, 1})
          perm.push_back(base[2 * i + j]);
  if (d == 4)
    perm.insert(perm.end(), {2, 3});
  for (auto &[c, line] : parts)
    line = reorder(s, line, perm);
  return r = collect_colour(s, parts);
}
using Raw = map<Combo, Mat>;
void sym2(const Space &Y, Raw &raw, int n) {
  auto &to = Y.places.at(Shape(2, 2));
  map<Combo, Mat> odd;
  for (auto &[key, f] : to) {
    auto &[p, u] = key;
    auto &v = odd.try_emplace(key, f.n, n).first->second;
    if (raw.count(key))
      v.view().plus(raw.at(key), inv(2));
    for (auto &[src, b] : raw) {
      auto &[q, r] = src;
      if (q.front() != p.front() || r.front() != u.front() ||
          r.back() != u.back() || q.size() != 3)
        continue;
      Q t = centre(change(q, p, true) * change(r, u, sp));
      if (t)
        v.view().plus(b, -centre(t * inv(2)));
    }
  }
  for (auto &[key, m] : odd)
    raw[key] = std::move(m);
}
Q expandedSlots(const Step &p, const Step &q, int l) {
  static map<pair<Step, Step>, Q> memo;
  auto [it, fresh] = memo.try_emplace({p, q});
  if (!fresh)
    return it->second;
  Line raw;
  for (auto &[v, g] : joined(p, true))
    for (auto &[w, h] : strip(p.back(), q.back(), false))
      raw[v + w] = centre(g.first * h.first);
  int diff = degree(p.back()) - degree(p.front());
  Vec perm;
  if (diff == 1)
    perm = {1, 2, 0, 3};
  else if (diff == 3)
    perm = {3, 4, 0, 5, 1, 2};
  else if (l == 2)
    perm = {2, 3, 0, 1, 4};
  else
    perm = {2, 0, 3, 1, 4};
  return it->second =
             coeff(reorder(p.front(), raw, perm), joined(q, true), false);
}
Mat deriv3(const Space &X, const Space &Y, View x, int choice = -1) {
  int e = degree(X.t) - X.y;
  assert((e == 0 || e == 1) && Y.y == X.y + 2 && horizontal(X.t, Y.t));
  Raw raw;
  for (int mode = 0; mode < (e ? 3 : 1); mode++) {
    // replace a scalar, or replace a double by a triple (1) or two doubles (2)
    if (choice >= 0 && choice != mode)
      continue;
    int l = mode == 0 ? 1 : 0, m = mode == 2 ? 1 : 2;
    Shape w = Shape(e, 2), f = mode == 1 ? Shape(1, 3) : Shape(e + 1, 2);
    auto a = groupby(X, w, l), b = groupby(Y, f, m);
    for (auto &[key, I] : a)
      if (b.count(key)) {
        auto &O = b.at(key);
        map<Combo, Mat> memo;
        for (auto &[p, B] : I)
          for (auto &[u, g] : B) {
            Mat z = readBlock(*g, x);
            if (!z.any())
              continue;
            int fac = mode == 1 ? 1 : -2;
            if (l) {
              z = mm(pulled(p, u, l), z);
              fac = X.y - e;
            }
            for (auto &[q, C] : O) {
              Q h = expandedSlots(p, q, m);
              if (!h)
                continue;
              for (int pos = 0; pos < 3; pos++)
                for (auto &[v, k] : replace3(u, pos, mode == 2)) {
                  if (!C.count(v))
                    continue;
                  auto &Z = memo[{q, v}];
                  if (!Z.m)
                    Z = pushed(q, v, m);
                  Combo dst{{q.begin() + m, q.end()}, {v.begin() + m, v.end()}};
                  auto &out =
                      raw.try_emplace(dst, C.at(v)->n, x.n).first->second;
                  addmul(out, Z, z, centre(centre(fac * k) * h));
                }
            }
          }
      }
  }
  if (e)
    sym2(Y, raw, x.n);
  return reduceOutput(Y, raw, x.n);
}
