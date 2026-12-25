// Keep the complete space for order-one multiplication by a quadratic.
static void save(string name, View a) {
  ofstream f(name, ios::binary);
  f.write((char *)&a.m, 4);
  f.write((char *)&a.n, 4);
  for (int i = 0; i < a.m; i++)
    f.write((char *)a[i], a.n);
  assert(f);
}

// Move every unchanged tail to the front. The last old letter has
// length i. All smaller and larger labels here describe slot counts.
struct Contacts {
  Paths &L, &R;
  int i, u, v;
  Shape mark;
  map<tuple<Shape, int, Shape>, Mat> memo;
  const Mat &corners(const Shape &s, int a, const Shape &w) {
    auto [it, add] = memo.try_emplace({s, a, w});
    auto &M = it->second;
    if (!add)
      return M;
    Shape in = add_one(w, i), out = add_one(add_one(w, u), v);
    M = Mat(R.rest(s, a, out).n, L.rest(s, a, in).n);
    if (!M.m || !M.n)
      return M;
    if (w.empty()) {
      // No shared prefix can contain a third column. Expose one
      // colour edge in the parent and the bracket pair on the right.
      if (!inside(s, Shape(5, 2)))
        return M;
      for (auto &[k, e] : L.pull(s, a, in, i)) {
        auto &[z, c, l] = k;
        assert(z == L.t && c == 0);
        for (auto &[m, f] : R.pull(s, a, out, u)) {
          auto &[q, b, g] = m;
          if (q != mark)
            continue;
          for (auto &[p, h] : R.pull(q, b, Shape(1, v), v)) {
            auto &[y, d, j] = p;
            assert(y == R.t && d == 0);
            auto &lab = links[a][0];
            int r = lab.find(b, g, j);
            addmul(M, mm(f.D, h.D), e.E, lab.B[r][l]);
          }
        }
      }
    } else {
      auto &br = R.pull(s, a, out, w[0]);
      for (auto &[k, e] : L.pull(s, a, in, w[0])) {
        if (!br.count(k))
          continue;
        auto &[q, b, h] = k;
        auto &A = corners(q, b, w.substr(1));
        if (A.any())
          addmul(M, br.at(k).D, mm(A, e.E));
      }
    }
    return M;
  }
  Mat run(const Matrices &src) {
    int h = src.begin()->second.n;
    auto dst = zeros(R.spaces(9), h);
    for (auto &[w, X] : src)
      if (multiplicity(w, i)) {
        auto rem = remove_one(w, i);
        auto t = add_one(add_one(rem, u), v);
        int coef = multiplicity(w, i) * sign((i - 1) * passed(w, i));
        coef *=
            sign((v - 1) * passed(add_one(rem, v), v) + (u - 1) * passed(t, u));
        if (!dst.count(t))
          continue;
        auto &J = R.layout(t).entry;
        for (auto &[q, p] : L.layout(w).entry) {
          if (!J.count(q))
            continue;
          auto e = J.at(q);
          const auto &F = corners(q.first, q.second, rem);
          if (F.any())
            tensor_add(dst.at(t).row(e.x, e.size()), X.row(p.x, p.size()), coef,
                       View{}, F);
        }
      }
    return gather(dst);
  }
};
Mat markings(Paths &L, Paths &R, const Matrices &W) {
  Mat C(size_of(R.spaces(9)), 0);
  for (int i = 3; i <= 5; i++) {
    Shape s = Shape(8 - i, 2) + Shape(i - 3, 1);
    for (int u = 2; 2 * u <= i + 1; u++) {
      int v = i + 1 - u;
      for (auto &q : grow(s, R.t, u))
        if (vertical(q, R.t)) {
          Contacts c{L, R, i, u, v, q, {}};
          Mat m = c.run(W);
          printf("mark %d -> %d %d via %s nonempty %d\n", i, u, v,
                 serial(q).c_str(), m.any());
          C = hcat(C, m);
        }
    }
  }
  return C;
}
Mat M2(Paths &L, Paths &R, int y, View X) {
  auto W = zeros(R.spaces(y + 2), X.n);
  multiply(L, R, y, 2, 0, scatter(X, L.spaces(y)), W);
  return gather(W);
}
