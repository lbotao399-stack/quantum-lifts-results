#include "rank.hpp"
#include "slots.cpp"
#include <fstream>
// Both paths use the signed three-colour multiplicities.
// The two input strips can now contain arbitrary dotted slots.
// The common diagram before the dotted insertion is a two-column rectangle.
using PathsState = map<Shape, int>;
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
static int choose(int x, int y) {
  int n = 1;
  for (int i = 1; i <= y; i++)
    n = n * (x - i + 1) / i;
  return n;
}
static int moment(int p, int q, int h, int k) {
  int a = 0;
  for (int i = 0; i <= p; i++)
    for (int j = 0; j <= q; j++)
      a = mod(a + sign(i + j) * 2 * choose(p, i) * choose(q, j) *
                      inv((i + h + 1) * (i + h + j + k + 2)));
  return centre(a);
}
static void reorder(PathsState &A, const Shape &s, const Vec &order) {
  Vec x = series(order.size());
  for (int h = 0; h < int(x.size()); h++) {
    int j = find(x.begin(), x.end(), order[h]) - x.begin();
    assert(j >= h && j < int(x.size()));
    for (; j > h; j--) {
      adjacent(A, s, j - 1);
      swap(x[j], x[j - 1]);
    }
  }
}
// Strip the alternating triple and collect the surviving ordered slots.
using Results = map<tuple<Shape, int, int>, PathsState>;
static const Results &terms(const Shape &s, const Shape &x, const Shape &z) {
  static map<tuple<Shape, Shape, Shape>, Results> memo;
  auto [it, add] = memo.try_emplace({s, x, z});
  auto &res = it->second;
  if (!add)
    return res;
  const int i = degree(x) - degree(s), j = degree(z) - degree(x);
  auto A = input_state(lift(s, x, z, true, true));
  const int k = i + j - 3;
  assert(k >= 0);
  for (int c = max(0, 3 - j); c <= min(3, i); c++) {
    int d = 3 - c, n = i - c, m = j - d;
    for (int f = 0; f <= n; f++)
      for (int g = 0; g <= m; g++) {
        int l = f + g, t = k - l;
        int a = sign(i + j + (i + 1) * j + d + (l + 1) * (t + 1) + c * m +
                     (n - f) * g);
        int w = centre(a * choose(i, c) * choose(j, d) * choose(n, f) *
                       choose(m, g) * moment(f, n - f, g, m - g));
        if (!w)
          continue;
        // Keep left survivors, right survivors and the three evaluated slots.
        Vec order;
        auto range = [&](int b, int e) {
          while (b < e)
            order.push_back(b++);
        };
        range(0, f);
        range(i, i + g);
        range(f, n);
        range(i + g, i + m);
        range(n, i);
        range(i + m, i + j);
        int flip = l > t;
        if (flip) {
          rotate(order.begin(), order.begin() + l, order.begin() + k);
          w *= sign(l * t);
        }
        PathsState D = A;
        reorder(D, s, order);
        for (auto &[q, b] : D)
          if (b) {
            Shape r = s;
            for (int h = 0; h < k; h++) {
              if (q[h] == len(r))
                r.push_back(0);
              ++r[q[h]];
            }
            if (width(r, 0) > 2 || !vertical(r, z))
              continue;
            auto &det = strip(r, z, true);
            int u = det.at(q.substr(k)).second;
            int &e = res[{r, min(l, t) + 1, flip}][q.substr(0, k)];
            e = centre(e + w * b * u);
          }
      }
  }
  return res;
}
static int outgoing(const Shape &s, const Shape &r, const Shape &y,
                    const Shape &v, const PathsState &state) {
  int n = degree(r) - degree(s), a = degree(v) - degree(s) - 1;
  PathsState q;
  for (auto &[x, h] : state)
    if (h)
      for (auto &[w, b] : strip(r, y, false))
        q[x + w] = centre(h * b.first);
  for (int k = n - 1; k >= 0; k--)
    adjacent(q, s, k);
  for (int k = n; k > a; k--)
    adjacent(q, s, k);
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
    assert(cas[2] == 9 && cas[3] == 9);
  }
  // K and the output exchange times K, for the two angular weights.
  const pair<Mat, Mat> &interaction(int a, int c) {
    auto [it, added] = channels.try_emplace({a, c});
    if (!added)
      return it->second;
    Local &l = links[a][c];
    int n = l.T.m;
    Mat A(n, n), K(n, n);
    assert(n);
    for (int k = 0; k < n; k++) {
      A[k][k] = centre(cas[get<0>(l.steps[k])] - cas[a] - 9);
      K[k][k] = centre(cas[c] - cas[a] - 18 - A[k][k]);
    }
    addmul(K, l.T, mm(A, l.T), -1);
    Mat T = mm(l.T, K);
    assert(T.buf == mm(K, l.T).buf);

    it->second = {std::move(K), std::move(T)};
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
  const Mat &pass(const Shape &z, const Shape &r, const Shape &y, int d,
                  const Shape &w) {
    auto [it, add] = store.try_emplace({z, r, y, d, w});
    Mat &M = it->second;
    if (!add)
      return M;

    assert(horizontal(r, y) && degree(y) == degree(r) + 2);
    M = Mat(out.rest(y, d, w).n, in.rest(z, d, w).n);
    if (!M.m || !M.n)
      return M;
    if (w.empty()) {
      assert(r == Shape(len(out.t) - 1, 2));
      assert(M.m == 1 && M.n == 1 && z == in.t && y == out.t);
      M[0][0] = 1;
      return M;
    }
    int k = w[0];
    auto &g = out.pull(y, d, w, k);
    for (auto &[input, e] : in.pull(z, d, w, k)) {
      auto &[x, h, j] = input;
      for (auto &v : grow(r, x, k)) {
        if (!vertical(v, x) || !inside(v, Shape(len(out.t) - 1, 2)))
          continue;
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
          auto &u = pass(x, v, q, b, w.substr(1));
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
    // The first spectator rows must fit both diagrams.
    if (!W.any() || width(s, 0) > 2)
      return;
    auto &lab = links[a][d];
    auto &ch = interaction(a, d);
    int col = lab.find(b, h, l);
    for (auto &[key0, state] : terms(s, x, z)) {
      auto &[r, u, flip] = key0;
      if (!inside(r, Shape(len(out.t) - 1, 2)))
        continue;
      int v = i + j - 1 - u;
      for (auto &y : options(r)) {
        const Mat &E = pass(z, r, y, d, w);
        if (!E.any())
          continue;
        Mat X = mm(W, tr(E));
        if (!X.any())
          continue;
        int f = scale;
        Shape a2 = v > 1 ? add_one(w, v) : w;
        Shape target = u > 1 ? add_one(a2, u) : a2;
        if (!dst.count(target))
          continue;
        if (u > 1)
          f *= sign(passed(target, u) * (u - 1));
        if (v > 1)
          f *= sign(passed(a2, v) * (v - 1));
        auto &T = flip ? ch.second : ch.first;
        const auto &p = out.layout(target).entry;
        for (auto &q : grow(s, y, u)) {
          if (!vertical(q, y))
            continue;
          int weight = outgoing(s, r, y, q, state);
          if (!weight)
            continue;
          for (int row = 0; row < T.m; row++) {
            int g = centre(f * weight * T[row][col]);
            if (!g)
              continue;
            auto [c, m, n] = lab.steps[row];
            Key key = u > 1 ? Key{s, a} : v > 1 ? Key{q, c} : Key{y, d};
            if (!p.count(key))
              continue;
            auto t = p.at(key);
            if (u == 1 && !dim(q, c))
              continue;
            Mat Z;
            if (u == 1) {
              auto e = one(q, c, which(s, q));
              Z = mm(single(e, s, a, c, m), X);
              if (v == 1) {
                auto e2 = one(y, d, which(q, y));
                Z = mm(single(e2, q, c, d, n), Z);
              }
            } else
              Z = Mat(X);
            if (v > 1) {
              auto &tails = out.pull(q, c, a2, v);
              auto e = tails.find({y, d, n});
              if (e == tails.end())
                continue;
              Z = mm(Z, tr(e->second.D));
              if (u > 1) {
                auto &first = out.pull(s, a, target, u);
                auto e2 = first.find({q, c, m});
                if (e2 == first.end())
                  continue;
                Z = mm(Z, tr(e2->second.D));
              }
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
        int singles = Y - len(w);
        for (int i = 1; i <= len(in.t); i++)
          for (int j = max(i, 2); j <= len(in.t); j++) {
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
