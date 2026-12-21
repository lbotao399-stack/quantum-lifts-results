using Word3 = tuple<int, int, int, int, int>;
using Modes3 = map<Word3, int>;
using Modes2 = map<tuple<int, int, int>, int>;
static Shape erase(Shape x) {
  assert(len(x) == 3);
  for (auto &b : x)
    --b;
  while (!x.empty() && !x.back())
    x.pop_back();
  return x;
}
struct Two {
  Paths &in, &out;
  Fan &oneq;
  Shape mtop;
  map<Pair, Mat> projector;
  map<tuple<int, int, Word3>, Modes2> entries;
  map<tuple<Shape, Shape, Shape, int, Shape>, Mat> store;
  Two(Paths &s, Paths &t, Fan &j)
      : in(s), out(t), oneq(j), mtop(shape("CCCB")) {}
  // Split inclusion B times this left inverse is the adjoint projector.
  const Mat &collapse(int a, int d) {
    auto [it, added] = projector.try_emplace({a, d});
    if (!added)
      return it->second;
    auto &l = links[a][d];
    auto &K = oneq.interaction(a, d).first;
    auto A = Mat(K);
    A.view().plus(mm(K, l.T), -1);
    A = scale(std::move(A), -inv(24));
    auto &B = l.B;
    if (!B.n) {
      assert(!A.any());
      return it->second = Mat(0, B.m);
    }
    Factor F{Mat(B)};
    assert(F.r == B.n);
    Vec rows(F.rows.begin(), F.rows.begin() + F.r);
    auto P = mm(invert(select_rows(B, rows)), select_rows(A, rows));
    assert(mm(P, B).view().isId() && mm(B, P).buf == A.buf);
    return it->second = std::move(P);
  }
  Modes3 swap_at(int a, int d, const Modes3 &v, int i) {
    Modes3 out;
    for (auto &[q, x] : v)
      if (x) {
        auto [b, c, h, j, k] = q;
        Local &l = i == 1 ? links[a][c] : links[b][d];
        int p = i == 1 ? l.find(b, h, j) : l.find(c, j, k);
        for (int r = 0; r < l.T.m; r++) {
          auto [u, y, z] = l.steps[r];
          auto &g = out[i == 1 ? Word3{u, c, y, z, k} : Word3{b, u, h, y, z}];
          g = centre(g + l.T[r][p] * x);
        }
      }
    return out;
  }
  // Average the six orders before collecting the two output edges.
  const Modes2 &fan(int a, int d, const Word3 &key) {
    auto [it, added] = entries.try_emplace({a, d, key});
    auto &res = it->second;
    if (!added)
      return res;
    Modes3 a1{{key, 1}};
    for (auto &[p, x] : swap_at(a, d, a1, 1))
      a1[p] += x;
    auto a2 = swap_at(a, d, a1, 2);
    auto a3 = swap_at(a, d, a2, 1);
    for (auto &v : {a2, a3})
      for (auto &[p, x] : v)
        a1[p] += x;
    for (auto &[p, x] : a1)
      if (mod(x)) {
        auto [b, c, h, j, k] = p;
        auto &l = links[a][c];
        auto &K = oneq.interaction(a, c).first;
        int f = l.find(b, h, j);
        for (int r = 0; r < K.m; r++)
          if (K[r][f]) {
            auto [e, u, v] = l.steps[r];
            auto &P = collapse(e, d);
            int col = links[e][d].find(c, v, k);
            for (int w = 0; w < P.m; w++) {
              int &z = res[{e, u, w}];
              z = centre(z + centre(x * inv(6)) * K[r][f] * P[w][col]);
            }
          }
      }
    return res;
  }
  const Mat &pass(const Shape &z, const Shape &m, const Shape &y, int d,
                  const Shape &w) {
    auto [it, added] = store.try_emplace({z, m, y, d, w});
    Mat &M = it->second;
    if (!added)
      return M;
    M = Mat(out.rest(y, d, w).n, in.rest(z, d, w).n);
    if (!M.m || !M.n)
      return M;
    if (w.empty()) {
      assert(m == mtop && z == in.t && y == out.t);
      M[0][0] = 1;
      return M;
    }
    int k = w[0];
    auto a = erase(z), b = erase(a);
    for (auto &[i, V] : in.pull(z, d, w, k)) {
      auto &[zz, c, l] = i;
      auto aa = erase(zz), bb = erase(aa);
      int x =
          centre(exchange(a, z, zz, aa, 3, k) * exchange(b, a, aa, bb, 3, k));
      if (!x)
        continue;
      for (auto &mmid : grow(m, mtop, k))
        if (horizontal(bb, mmid)) {
          int r = centre(x * transport(b, m, mmid, bb, -2, k));
          if (!r)
            continue;
          for (auto &[j, W] : out.pull(y, d, w, k)) {
            auto &[yy, e, jj] = j;
            if (e != c || l != jj || !horizontal(mmid, yy))
              continue;
            int h = centre(r * transport(m, y, yy, mmid, -2, k));
            if (!h)
              continue;
            auto &N = pass(zz, mmid, yy, c, w.substr(1));
            if (N.any())
              addmul(M, W.D, mm(N, V.E), h);
          }
        }
    }
    return M;
  }
  void active(const Shape &s, int a, const Shape &x, int b, int h,
              const Shape &v, int c, int j, const Shape &z, int d, int k,
              const Shape &w, int mult, View W, Matrices &dst) {
    if (len(z) != 3 || z[2] < 2 || !W.any())
      return;
    auto a0 = erase(z), r = erase(a0);
    if (!inside(s, r))
      return;
    int p = degree(r) - degree(s);
    assert(p == 0 || p == 1);
    int coef = 0;
    for (auto &[path, t] : lift(s, x, v, true, true))
      for (auto &[u, l] : strip(v, z, true)) {
        Shape word = path + u;
        if (after(s, word.substr(0, p)) != r ||
            after(s, word.substr(0, p + 3)) != a0)
          continue;
        int e1 = strip(r, a0, true).at(word.substr(p, 3)).second;
        int e2 = strip(a0, z, true).at(word.substr(p + 3)).second;
        coef = centre(coef + centre(t.first * l.first) * centre(e1 * e2));
      }
    if (!coef)
      return;
    Shape last = add_one(w, 2 + p), target = add_one(last, 2);
    mult = centre(mult * coef *
                  sign(passed(target, 2) + passed(last, 2 + p) * (1 + p)));
    auto &layout = out.layout(target).entry;
    if (!layout.count({s, a}))
      return;
    auto pos = layout.at({s, a});
    View Z{dst.at(target)[pos.x], pos.n, pos.h, pos.h};
    for (auto &m : endings(r, mtop))
      for (auto &y : endings(m, out.t)) {
        auto &E = pass(z, m, y, d, w);
        if (!E.any())
          continue;
        auto R = mm(W, tr(E));
        if (!R.any())
          continue;
        PathsState state;
        for (auto &[u, t] : strip(s, r, true))
          for (auto &[k, l] : lift(r, m, y, false, false))
            state[u + k] = centre(t.first * l.first);
        Shape perm{char(p), char(p + 2), char(p + 1), char(p + 3)};
        if (p)
          perm += char(0);
        reorder(state, s, perm);
        for (auto &q : grow(s, y, 2))
          if (vertical(q, y)) {
            int f =
                centre(mult * coeff(state, lift(s, q, y, true, true), false));
            if (!f)
              continue;
            for (auto &[lbl, num] : fan(a, d, {b, c, h, j, k}))
              if (num) {
                auto [e, idx, idy] = lbl;
                auto &T = out.pull(s, a, target, 2);
                auto it = T.find({q, e, idx});
                if (it == T.end())
                  continue;
                auto &U = out.pull(q, e, last, 2 + p);
                auto jt = U.find({y, d, idy});
                if (jt == U.end())
                  continue;
                addmul(Z, mm(R, tr(jt->second.D)), tr(it->second.D),
                       centre(f * num));
              }
          }
      }
  }
  // Input representative supported on five pairs or three pairs and a triple.
  Matrices run(const Matrices &src, int Y, int filter = 0) {
    auto dst = zeros(out.spaces(Y - 1), 1);
    for (auto &[w, V] : src)
      if (V.any()) {
        assert(serial(w) == "BBBBB" || serial(w) == "BBBC");
        for (int ik : {222, 123, 223}) {
          if (filter && filter != ik)
            continue;
          int i = ik / 100, k = ik % 10;
          int n = multiplicity(w, 2), m = multiplicity(w, 3);
          int f = ik == 222   ? -n * (n - 1) * (n - 2) / 6
                  : ik == 123 ? centre((Y - len(w)) * n * m * inv(2))
                              : -n * (n - 1) * m;
          if (!f)
            continue;
          Shape l = i == 1 ? w : remove_one(w, 2), t = remove_one(l, 2),
                rem = remove_one(t, k);
          f *= sign(passed(l, 2) + (k - 1) * passed(t, k));
          for (auto &[key, pos] : in.layout(w).entry) {
            auto &[pre, u] = key;
            View Z{V[pos.x], pos.n, pos.h, pos.h};
            if (!Z.any())
              continue;
            auto suffix = [&](Shape s, int a, Shape x, int b, int h, View R,
                              int g) {
              for (auto &[head, F] : in.pull(x, b, l, 2)) {
                auto &[v, c, j] = head;
                Mat M = mm(R, tr(F.E));
                if (!M.any())
                  continue;
                for (auto &[edge, G] : in.pull(v, c, t, k)) {
                  auto &[z, d, h3] = edge;
                  auto N = mm(M, tr(G.E));
                  active(s, a, x, b, h, v, c, j, z, d, h3, rem, g, N, dst);
                }
              }
            };
            if (i == 1) {
              for (int corner : corners(pre)) {
                auto s = drop(pre, corner);
                auto e = one(pre, u, corner);
                int g = centre(f * mod(ntab(s) * inv(ntab(pre))));
                for (auto [a, h, start, n] : index1(s, u).choices) {
                  Mat W = mm(e->E.row(start, n), Z);
                  if (W.any())
                    suffix(s, a, pre, u, h, W, g);
                }
              }
            } else
              for (auto &[head, F] : in.pull(pre, u, w, i)) {
                auto &[x, b, h] = head;
                auto M = mm(Z, tr(F.E));
                if (M.any())
                  suffix(pre, u, x, b, h, M, f);
              }
          }
        }
      }
    return dst;
  }
};
