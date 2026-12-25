#include "rank.hpp"
#include "slots.cpp"
#include <fstream>
// Vertical triple to horizontal pair in the relative G2 complex.
// Only singles and pairs occur on the reduced length-ten witness.
// See the ordered kernel in ../g2_d2_20261219/KERNEL.md.
using PathsState = map<Shape, int>;
static Shape erase_three(Shape z) {
  assert(len(z) >= 3);
  for (int k = 0; k < 3; ++k)
    --z[k];
  while (!z.empty() && !z.back())
    z.pop_back();
  return z;
}
static map<Shape, int> input_state(const Strip &raw) {
  PathsState v;
  for (auto &[w, e] : raw)
    v[w] = e.first;
  return v;
}
static void adjacent(PathsState &v, const Shape &s, int k) {
  PathsState next;
  for (auto &[q, f] : v)
    if (f) {
      int x = q.at(k), y = q.at(k + 1);
      int d = width(s, y) - y - width(s, x) + x + (x == y);
      for (int u = 0; u < k; u++)
        d += (q[u] == y) - (q[u] == x);
      int b = inv(d);
      next[q] = centre(next[q] + f * b);
      if (abs(d) > 1) {
        Shape t = q;
        swap(t[k], t[k + 1]);
        next[t] = centre(next[t] + f * (1 - b));
      }
    }
  v.swap(next);
}
static int incoming(const Shape &s, const Shape &x, const Shape &z,
                    const Shape &r) {
  if (!vertical(s, r))
    return 0;
  return coeff(input_state(lift(s, x, z, true, true)),
               lift(s, r, z, true, true), false);
}
static int outgoing(const Shape &s, const Shape &r, const Shape &y,
                    const Shape &v) {
  int n = degree(r) - degree(s);
  PathsState q = input_state(lift(s, r, y, true, false));
  for (int k = n - 1; k >= 0; k--)
    adjacent(q, s, k);
  assert(n <= 1 && degree(v) == degree(s) + 1);
  return coeff(q, lift(s, v, y, true, true), false);
}
struct Fan {
  Paths &in, &out;
  vector<int> cas;
  map<Pair, pair<Mat, Mat>> channels;
  map<tuple<Shape, Shape, Shape, int, Shape>, Mat> store;
  map<Shape, vector<Shape>> ys;
  Fan(Paths &H, Paths &V, istream &is) : in(H), out(V), cas(nodes.size()) {
    for (int &v : cas)
      assert(is >> v);
    assert(cas[1] == 24);
  }
  // Single-pair and pair-pair channels, in the common factor lambda/2.
  const pair<Mat, Mat> &interaction(int a, int c) {
    auto [it, added] = channels.try_emplace({a, c});
    if (!added)
      return it->second;
    Local &l = links[a][c];
    int n = l.T.m;
    Mat A(n, n), K(n, n);
    assert(n);
    for (int k = 0; k < n; k++) {
      A[k][k] = centre(cas[get<0>(l.steps[k])] - cas[a] - 24);
      K[k][k] = centre(cas[c] - cas[a] - 48 - A[k][k]);
    }
    addmul(K, l.T, mm(A, l.T), -1);
    Mat T = mm(l.T, K);
    assert(T.buf == mm(K, l.T).buf);
    Mat KP(scale(K, -4 * inv(3)));
    KP.view().plus(T, -8 * inv(3));
    it->second = {std::move(K), std::move(KP)};
    return it->second;
  }
  const vector<Shape> &options(const Shape &r) {
    auto [it, added] = ys.try_emplace(r);
    if (added && inside(r, out.t)) {
      set<Shape> ends;
      for (auto &u : grow(r, out.t, 1))
        for (auto &v : grow(u, out.t, 1))
          if (horizontal(r, v))
            ends.insert(v);
      it->second.assign(ends.begin(), ends.end());
    }
    return it->second;
  }
  // Move both active strips through each remaining block,
  // projecting at the other end after the colour edges agree.
  const Mat &pass(const Shape &r, const Shape &z, const Shape &y, int d,
                  const Shape &w) {
    auto [it, add] = store.try_emplace({r, z, y, d, w});
    Mat &M = it->second;
    if (!add)
      return M;

    assert(horizontal(r, y) && degree(y) == degree(r) + 2);
    M = Mat(out.rest(y, d, w).n, in.rest(z, d, w).n);
    if (!M.m || !M.n)
      return M;
    if (w.empty()) {
      assert(M.m == 1 && M.n == 1 && z == in.t && y == out.t);
      M[0][0] = r == erase_three(in.t);
      return M;
    }
    int k = w[0];
    auto &g = out.pull(y, d, w, k);
    for (auto &[input, e] : in.pull(z, d, w, k)) {
      auto &[x, h, j] = input;
      // Intermediate triples can involve rows beyond the first three.
      for (auto &v : grow(r, x, k)) {
        if (!vertical(v, x))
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
              const Shape &z, int d, int l, const Shape &w, int i, int scale,
              View W, Matrices &dst) {
    if (!W.any())
      return;

    for (auto &r : grow(s, z, i - 1)) {
      if (!vertical(r, z))
        continue;
      int pre = incoming(s, x, z, r);
      if (!pre)
        continue;
      assert(degree(r) - degree(s) == i - 1);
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

        int f = centre(pre * scale);
        Shape target = i == 1 ? w : add_one(w, 2);
        if (!dst.count(target))
          continue;
        if (i == 2)
          f *= sign(passed(target, 2));
        auto &T = i == 1 ? ch.first : ch.second;
        const auto &p = out.layout(target).entry;
        for (auto &q : grow(s, y, 1)) {
          if (!vertical(q, y))
            continue;
          int weight = outgoing(s, r, y, q);
          if (!weight)
            continue;
          for (int row = 0; row < T.m; row++) {
            int g = centre(f * weight * T[row][col]);
            if (!g)
              continue;
            auto [c, m, n] = lab.steps[row];
            Key key = i == 2 ? Key{q, c} : Key{y, d};
            if (!p.count(key) || !dim(q, c))
              continue;
            auto t = p.at(key);
            auto e = one(q, c, which(s, q));
            Mat Z = mm(single(e, s, a, c, m), X);
            if (i == 1) {
              auto e2 = one(y, d, which(q, y));
              Z = mm(single(e2, q, c, d, n), Z);
            } else {
              auto &tails = out.pull(q, c, target, 2);
              auto f2 = tails.find({y, d, n});
              if (f2 == tails.end())
                continue;
              Z = mm(Z, tr(f2->second.D));
            }
            View M{dst.at(target)[t.x], t.n, t.h, t.h};
            M.plus(Z, g);
          }
        }
      }
    }
  }

  Matrices run(const Matrices &src, int Y, int filter = 0) {
    auto dst = zeros(out.spaces(Y), 1);
    for (auto &[w, C] : src)
      if (C.any()) {
        assert(w == Shape(len(w), 2));
        int singles = Y - len(w);
        for (int i = 1; i <= 2; i++) {
          constexpr int j = 2;
          if (filter && filter != 10 * i + j)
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

                Mat X = mm(M, tr(e.E));
                if (!X.any())
                  continue;
                for (int k : corners(q)) {
                  Shape s = drop(q, k);
                  auto pre = one(q, c, k);
                  int f = centre(mod(ntab(s) * inv(ntab(q))) * count);
                  for (auto [a, h, start, n] : index1(s, c).choices) {
                    Mat W = mm(pre->E.row(start, n), X);
                    active(s, a, q, c, h, z, d, l, rem, i, f, W, dst);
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

                  Mat W = mm(X, tr(h2.E));
                  active(q, c, x, b, h, z, d, l, rem, i, count, W, dst);
                }
              }
            }
          }
        }
      }
    return dst;
  }
};
