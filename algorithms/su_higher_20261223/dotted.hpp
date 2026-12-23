
// Restrict the second triangle to outputs with one triple. Sources
// have only singles, pairs and at most one triple. See CLOSURE.md.
struct Second : Fan {
  using Fan::Fan;
  map<tuple<Shape, Shape, Shape, int, Shape>, Mat> cache2;
  const Shape end = {9, 2, 2, 2};
  // Express the two angular factors on K and (1+T)K in that order.
  static Pair rotated(const Shape &s, const Shape &x, const Shape &z,
                      const Shape &r, int i, int j) {
    int n = i + j - 3;
    auto final = lift(s, r, z, true, true);
    auto input = input_state(lift(s, x, z, true, true));
    int a = 0, b = 0;
    for (int k = 0; k <= n; k++) {
      auto temp = input;
      for (int h = 0; h < n - k; h++)
        for (int l = i + h - 1; l >= k + h; l--)
          adjacent(temp, s, l);
      int w = coeff(temp, final, false);
      int p = 0, q = 0;
      if (n == 0) {
        assert(i == 1 && j == 2);
        p = 6;
      } else if (n == 1) {
        assert(i == 2 && j == 2);
        p = k ? 4 : -8;
        q = k ? 8 : -4;
      } else {
        assert(i == 2 && j == 3);
        p = k == 0 ? 9 : k == 1 ? 6 : 1;
        q = k == 0 ? 3 : k == 1 ? 6 : 3;
      }
      a = centre(a + w * p);
      b = centre(b + w * q);
    }
    return {centre((a - b) * inv(6)), centre(b * inv(6))};
  }
  // Carry the intermediate diagram explicitly. There can be more
  // than one removable vertical triple on a four-row input.
  const Mat &pass(const Shape &r, const Shape &z, const Shape &y, int d,
                  const Shape &w) {
    auto [it, add] = cache2.try_emplace({r, z, y, d, w});
    Mat &M = it->second;
    if (!add)
      return M;
    assert(horizontal(r, y) && degree(y) == degree(r) + 2);
    M = Mat(out.rest(y, d, w).n, in.rest(z, d, w).n);
    if (!M.m || !M.n)
      return M;
    if (w.empty()) {
      assert(M.m == 1 && M.n == 1 && z == in.t && y == out.t);
      M[0][0] = int(r == end);
      return M;
    }
    int k = w[0];
    auto &g = out.pull(y, d, w, k);
    for (auto &[input, e] : in.pull(z, d, w, k)) {
      auto &[x, h, j] = input;
      for (auto &v : grow(r, x, k)) {
        if (!inside(v, end) || !vertical(v, x))
          continue;
        assert(vertical(r, v));
        int first = exchange(r, z, x, v, 3, k);
        if (!first)
          continue;
        for (auto &[output, f] : g) {
          auto &[q, b, l] = output;
          if (h != b || l != j || !horizontal(v, q))
            continue;
          int second = transport(r, y, q, v, -2, k);
          if (!second)
            continue;
          auto &u = pass(v, x, q, b, w.substr(1));
          if (u.any())
            addmul(M, f.D, mm(u, e.E), first * second);
        }
      }
    }
    return M;
  }

  // W is the input with both edges exposed. Its rows are all
  // prefix coordinates and the spectator-tail index varies fastest.
  void active(const Shape &s, int a, const Shape &x, int b, int h,
              const Shape &z, int d, int l, const Shape &w, int i, int j,
              int scale, View W, Matrices &dst) {
    if (len(z) < 3 || !W.any())
      return;

    for (auto &r : grow(s, z, i + j - 3)) {
      if (!inside(r, end) || !vertical(r, z))
        continue;
      auto [aa, bb] = rotated(s, x, z, r, i, j);
      if (!aa && !bb)
        continue;
      assert(degree(r) - degree(s) == i + j - 3);
      auto &lab = links[a][d];
      auto &ch = interaction(a, d);
      int col = lab.find(b, h, l);
      for (auto &y : options(r)) {
        const Mat &E = pass(r, z, y, d, w);
        if (!E.any())
          continue;
        Mat X = mm(W, tr(E));
        if (!X.any())
          continue;
        int surplus = i + j - 3;
        {
          constexpr int u = 1;
          int v = surplus + 1;
          int f = centre(scale);
          Shape a2 = v > 1 ? add_one(w, v) : w;
          Shape target = a2;
          if (!dst.count(target))
            continue;
          if (v > 1)
            f *= sign(passed(a2, v) * (v - 1));
          auto &T = ch.first;
          const auto &p = out.layout(target).entry;
          for (auto &q : grow(s, y, u)) {
            if (!vertical(q, y))
              continue;
            int weight = outgoing(s, r, y, q);
            if (!weight)
              continue;
            for (int row = 0; row < T.m; row++) {
              int g =
                  centre(f * weight *
                         centre(aa * T[row][col] + bb * ch.second[row][col]));
              if (!g)
                continue;
              auto [c, m, n] = lab.steps[row];
              Key key = v > 1 ? Key{q, c} : Key{y, d};
              if (!p.count(key))
                continue;
              auto t = p.at(key);
              if (!dim(q, c))
                continue;
              auto e = one(q, c, which(s, q));
              Mat Z = mm(single(e, s, a, c, m), X);
              if (v == 1) {
                auto e2 = one(y, d, which(q, y));
                Z = mm(single(e2, q, c, d, n), Z);
              } else {
                auto &tails = out.pull(q, c, a2, v);
                auto last = tails.find({y, d, n});
                if (last == tails.end())
                  continue;
                Z = mm(Z, tr(last->second.D));
              }
              View M{dst.at(target)[t.x], t.n, t.h, t.h};
              M.plus(Z, g);
            }
          }
        }
      }
    }
  }
  Matrices run(const Matrices &src, int Y) {
    auto dst = zeros(out.spaces(Y), 1);
    for (auto &[w, C] : src)
      if (C.any())
        assert(!w.empty() && w.back() <= 3 && multiplicity(w, 3) <= 1);
    for (auto &[w, C] : src)
      if (C.any() && multiplicity(w, 3) == 1) {
        int singles = Y - len(w);
        for (int i = 1; i <= 2; i++)
          for (int j = max(i, 2); j <= 3; j++) {
            if (i == 1 && j == 3)
              continue;
            int mi = i == 1 ? singles : multiplicity(w, i),
                mj = multiplicity(w, j);
            int count = i == j ? mi * (mi - 1) / 2 : mi * mj;
            if (!count)
              continue;
            Shape v = i == 1 ? w : remove_one(w, i), rem = remove_one(v, j);
            if (i > 1)
              count *= sign((i - 1) * passed(w, i));
            count *= sign((j - 1) * passed(v, j));
            for (auto &[r, p] : in.layout(w).entry) {
              auto &[q, c] = r;
              View M{C[p.x], p.n, p.h, p.h};
              if (!M.any())
                continue;
              if (i == 1) {
                for (auto &[head, e] : in.pull(q, c, w, j)) {
                  auto &[z, d, l] = head;
                  if (len(z) < 3)
                    continue;
                  Mat X = mm(M, tr(e.E));
                  if (!X.any())
                    continue;
                  for (int k : corners(q)) {
                    Shape s = drop(q, k);
                    auto pre = one(q, c, k);
                    int f = centre(mod(ntab(s) * inv(ntab(q))) * count);
                    for (auto [a, h, start, n] : index1(s, c).choices) {
                      Mat W = mm(pre->E.row(start, n), X);
                      active(s, a, q, c, h, z, d, l, rem, i, j, f, W, dst);
                    }
                  }
                }
              } else {
                for (auto &[first, e] : in.pull(q, c, w, i)) {
                  auto &[x, b, h] = first;
                  Mat X = mm(M, tr(e.E));
                  if (!X.any())
                    continue;
                  for (auto &[second, h2] : in.pull(x, b, v, j)) {
                    auto &[z, d, l] = second;
                    if (len(z) < 3)
                      continue;
                    Mat W = mm(X, tr(h2.E));
                    active(q, c, x, b, h, z, d, l, rem, i, j, count, W, dst);
                  }
                }
              }
            }
          }
      }
    return dst;
  }
};
