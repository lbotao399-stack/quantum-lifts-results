// Append a cycle of four adjoints in the endpoint basis.
// Move the four new singles into the symmetric prefix on both tensors.
const Kernel &fourColour(const Step &u) {
  static map<Step, Kernel> memo;
  auto [it, fresh] = memo.try_emplace(u);
  auto &r = it->second;
  if (fresh) {
    auto v = expand(joined(u, sp));
    auto &t = u.back(), &s = u.front();
    int d = degree(t) - degree(s);
    Bundle parts;

    for (auto &[b, g] : open_edge(t))
      for (auto &[c, h] : open_edge(b))
        for (auto &[d1, f1] : open_edge(c))
          for (auto &[d2, n] : open_edge(d1))
            for (auto &[a, k] : v)
              parts[d2]
                   [a + edge(t, b) + edge(b, c) + edge(c, d1) + edge(d1, d2)] =
                       centre(centre(g * h) * centre(k * centre(f1 * n)));
    Vec perm = {d, d + 2, d + 3, d + 4, d + 5, d + 6, d + 7, d + 1};
    for (int i = 0; i < d; i++)
      perm.push_back(i);
    for (auto &[c, line] : parts)
      line = reorder(s, line, perm);
    r = collect_colour(s, parts);
  }
  return r;
}
const map<Step, int> &fourSlots(const Step &p, const Shape &T) {
  static map<pair<Step, Shape>, map<Step, int>> memo;
  auto [it, fresh] = memo.try_emplace({p, T});
  auto &r = it->second;
  if (fresh) {
    Shape s = p.front(), t = p.back();
    int d = degree(t) - degree(s);
    assert(horizontal(t, T) && degree(T) - degree(t) == 4);
    Line a;
    for (auto &[v, f] : joined(p, true))
      for (auto &[w, h] : strip(t, T, false))
        a[v + w] = centre(f.first * h.first);
    Vec perm = {d, d + 1, d + 2, d + 3};
    for (int i = 0; i < d; i++)
      perm.push_back(i);
    a = reorder(s, a, perm);
    for (auto &[v, k] : a)
      if (k) {
        Step b{s};
        for (int i : {0, 1, 2, 3})
          b.push_back(finish(b.back(), v.substr(i, 1)));
        int pos = 4, x = k;
        for (int j = 1; j < int(p.size()); j++) {
          int h = degree(p[j]) - degree(p[j - 1]);
          auto w = v.substr(pos, h);
          auto u = finish(b.back(), w);
          if (!vertical(b.back(), u)) {
            x = 0;
            break;
          }
          x = centre(x * strip(b.back(), u, true).at(w).second);
          b.push_back(u);
          pos += h;
        }
        if (x)
          r[b] = centre(r[b] + x);
      }
  }
  return r;
}
Mat four(const Space &x, const Space &y, View a) {
  assert(a.m == x.n && y.y == x.y + 4);
  map<Combo, Mat> raw;
  for (auto &[w, tbl] : x.places) {
    auto &to = y.places.at(w);
    for (auto &[key, f] : tbl) {
      auto [p, u] = key;
      auto b = readBlock(f, a);
      if (!b.any())
        continue;
      for (auto &[q, g] : fourSlots(p, y.t))
        if (g)
          for (auto &[v, h] : fourColour(u))
            if (h) {
              Combo finish{{q.begin() + 4, q.end()}, {v.begin() + 4, v.end()}};
              auto dst = to.find(finish);
              if (dst == to.end())
                continue;
              bool supported = true;
              for (int i = 1; i <= 4; i++)
                if (!id.count(v[i]) || !info.count(q[i]) ||
                    !dim(q[i], id.at(v[i])))
                  supported = false;
              if (!supported)
                continue;
              auto [it, fresh] = raw.try_emplace(finish, dst->second.n, a.n);
              Mat z = pushed(q, v, 4);
              addmul(it->second, z, b, centre(g * h));
            }
    }
  }
  return reduceOutput(y, raw, a.n);
}
