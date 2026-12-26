using Hit = tuple<string, Part, int>;
map<Hit, int> cols;
void enumerate_hits(const Part &t) {
  for (auto &[l, S] : parents_of(t, 1, 4)) {
    for (auto &u : S)
      for (int j = 0; j < hook(u, t, 1).n(); j++) {
        Part h = l == 2 ? part("FBBB") : D;
        if ((t == part("HCCB") || t == part("GDCB")) && inside(h, u))
          cols.emplace(Hit{"T", u, j}, int(cols.size()));
        if (l == 2 && hook(D, u, 1).n())
          cols.emplace(Hit{"P", u, j}, int(cols.size()));
      }
  }
}
// P evaluates a product with two quadratic hooks. T contracts the
// first hook to a scalar before evaluating its translated first line.
Mat on_left(Part s, Part t, int k, int l, const Family &f) {
  auto v = listChannels(s, t, k);
  Mat M(cols.size(), v.size() * f.h);
  Part a = l == 2 ? part("FBBB") : D;
  if (l > 4)
    return M;
  for (int i = 0; i < v.size(); i++) {
    auto [u, g, j] = v[i];
    Hit h{"T", u, j};
    if (cols.count(h) && inside(s, a) && degree(a) - degree(s) == k) {
      Poly X;
      auto &q = hook(s, u, 1);
      for (int b = 0; b < q.u.size(); b++) {
        auto &c = q.u[b];
        if (!inside(c, a) || !horizontal(s, a))
          continue;
        auto &w = split(c, u, 1, 1);
        if (!w.count(a))
          continue;
        int r = centre(q.E[b][g] * w.at(a).first);
        if (r)
          append(X, f.term.at(degree(s)), {s, 0}, {a, 0}, 6 * k + 5, r);
      }
      if (l == 2)
        X = differentiate(a, X, 17)[D];
      auto V = mm(current, coordinates(X, f.h));
      M.sub(cols.at(h), i * f.h, 1, f.h).assign(V);
    }
    h = {"P", u, j};
    if (l == 2 && s == D) {
      assert(k == 2 && g == 0);
      auto V = mm(current, coordinates(f.term.at(10), f.h));
      M.sub(cols.at(h), i * f.h, 1, f.h).assign(V);
    }
  }
  return M;
}

// Two successive contractions on different circles of the scalar HBBB.
Mat twice(Part s, Part t, int k, int l, const Family &f) {
  auto w = listChannels(s, t, k);
  Mat M(1, f.h * w.size());
  auto a = part("HBBB");
  if (t != part("HCCB") || !inside(s, a))
    return M;
  for (int j = 0; j < w.size(); j++) {
    auto X = unpair(s, t, w[j]);
    for (int i = k; i < k + l; i++)
      X = moveone(s, std::move(X), i);
    map<Part, int> weights;
    for (auto &[path, v] : X)
      if (v && path.at(k + l) == 1 && path.at(k + l + 1) == 2) {
        Part b = s;
        b.resize(len(t));
        for (int i = 0; i < k; i++)
          b[path[i]]++;
        while (b.size() && !b.back())
          b.pop_back();
        if (!horizontal(s, b) || !horizontal(b, a))
          continue;
        inc(weights[b], v);
      }
    Poly z;
    for (auto &[u, v] : weights)
      if (v) {
        Poly m;
        append(m, f.term.at(degree(s)), {s, 0}, {u, 0}, 6 * k + 5, 1);
        append(z, m, {u, 0}, {a, 0}, 6 * l + 5, v);
      }
    auto b = part("FBBB");
    auto p = differentiate(a, z, 17);
    auto q = differentiate(b, p[b], 17);
    M.col(j * f.h, f.h).assign(mm(current, coordinates(q[D], f.h)));
  }
  return M;
}
