#pragma once
#include "batched.hpp"
static int smallfac(int x) {
  int m = 1;
  while (x > 1)
    m *= x--;
  return m;
}
static int choose_small(int n, int k) {
  return smallfac(n) / (smallfac(k) * smallfac(n - k));
}
// The ordered triangular moment after averaging within input blocks.
static int triangle(int i, int j, int a, int b, int c, int d) {
  const int p = i - a - b, q = j - c - d;
  assert(p >= 0 && q >= 0 && p + q == 3);
  int f = smallfac(i) * smallfac(j) /
          (smallfac(p) * smallfac(q) * smallfac(a) * smallfac(b) * smallfac(c) *
           smallfac(d));
  int e =
      (a + b) * (i - 1) + a + b + c + d + a * b + a * c + b * c + b * d + c * d;
  int z = 0;
  for (int x = 0; x <= a; ++x)
    for (int y = 0; y <= d; ++y)
      z += choose_small(a, x) * choose_small(d, y) * smallfac(c + y) *
           smallfac(x + d - y) * smallfac(b + a - x);
  return centre(sign(e) * f * centre(2 * z * inv(smallfac(a + b + c + d + 2))));
}
// Follow a permutation in dual seminormal coordinates, first new slot on the
// left.
static void reorder(PathsState &g, const Shape &s, const Vec &order) {
  auto used = series(order.size());
  for (int i = 0; i < int(order.size()); i++) {
    int j = i;
    while (used.at(j) != order[i])
      ++j;
    for (; j > i; j--) {
      adjacent(g, s, j - 1);
      swap(used[j - 1], used[j]);
    }
  }
}
static Shape successive(Shape v, const Shape &word) {
  for (int i : word) {
    if (i == len(v))
      v += char(1);
    else
      ++v.at(i);
  }
  return v;
}
// Project on the removed strip keeping each surplus tableau separately.
static PathsState contract(const PathsState &data, const Shape &before,
                           const Shape &after, int n, bool dual = false) {
  PathsState ans;
  for (auto &[q, f] : data) {
    auto tail = q.substr(n);
    const auto &S = strip(before, after, !dual);
    auto it = S.find(tail);
    if (it == S.end())
      continue;
    Shape head = q.substr(0, n);
    ans[head] = centre(ans[head] + f * it->second.second);
  }
  return ans;
}
static PathsState insert_strip(const PathsState &src, const Shape &r,
                               const Shape &y, bool anti) {
  PathsState v;
  for (auto &[q, f] : src)
    if (f)
      for (auto &[t, g] : strip(r, y, anti))
        v[q + t] = centre(f * g.first);
  return v;
}
static void add_interval(Vec &v, int a, int b) {
  for (int k = a; k < b; k++)
    v.push_back(k);
}
using Routes = map<Shape, map<Shape, Pair>>;
// A route is labelled by the intermediate shape, the output and the first
// output block. The pair of weights multiplies K and TK, respectively.
struct FullTriangle : Fan {
  Shape end;
  map<tuple<Shape, Shape, Shape>, map<Shape, Routes>> local;
  map<tuple<Shape, Shape, Shape, int, Shape>, Mat> cache2;
  FullTriangle(Paths &a, Paths &b, istream &is, Shape r)
      : Fan(a, b, is), end(r) {
    assert(vertical(end, in.t) && horizontal(end, out.t));
    assert(degree(in.t) == degree(end) + 3 && degree(out.t) == degree(end) + 2);
  }
  const map<Shape, Routes> &make(const Shape &s, const Shape &x,
                                 const Shape &z) {
    auto [it, fresh] = local.try_emplace({s, x, z});
    auto &R = it->second;
    if (!fresh)
      return R;
    const int i = degree(x) - degree(s), j = degree(z) - degree(x),
              n = i + j - 3;
    auto data = input_state(lift(s, x, z, true, true));
    assert(i <= j && i > 0 && n >= 0);
    set<Shape> rr;
    for (int a : corners(z)) {
      auto t = drop(z, a);
      for (int b : corners(t))
        if (b < a) {
          auto v = drop(t, b);
          for (int c : corners(v))
            if (c < b) {
              auto r = drop(v, c);
              if (inside(s, r) && inside(r, end))
                rr.insert(r);
            }
        }
    }
    for (int a = 0; a <= i; a++)
      for (int b = 0; b <= i - a; b++)
        for (int c = 0; c <= j; c++) {
          int d = n - a - b - c;
          if (d < 0 || c + d > j)
            continue;
          int l = a + c, h = b + d;
          int f = triangle(i, j, a, b, c, d);
          bool reverse = l > h;
          Vec perm;
          auto left = [&] {
            add_interval(perm, 0, a);
            add_interval(perm, i, i + c);
          };
          auto right = [&] {
            add_interval(perm, a, a + b);
            add_interval(perm, i + c, i + c + d);
          };
          if (reverse) {
            right();
            left();
            f *= sign(l * h);
            swap(l, h);
          } else {
            left();
            right();
          }
          add_interval(perm, a + b, i);
          add_interval(perm, i + c + d, i + j);
          PathsState input = data;
          reorder(input, s, perm);
          for (auto &r : rr) {
            auto v = contract(input, r, z, n);
            if (v.empty())
              continue;
            for (auto &y : options(r)) {
              auto output = insert_strip(v, r, y, false);
              for (int k = n - 1; k >= 0; k--)
                adjacent(output, s, k);
              for (int k = n; k > l; k--)
                adjacent(output, s, k);
              for (auto &q : grow(s, y, 1 + l))
                if (vertical(q, y)) {
                  int a0 = coeff(output, lift(s, q, y, true, true), false);
                  if (a0) {
                    auto &weights = R[r][y][q];
                    auto &val = reverse ? weights.second : weights.first;
                    val = centre(val + f * a0);
                  }
                }
            }
          }
        }
    return R;
  }
  // FULL ACTION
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
    auto &m = out.rest(y, d, w);
    for (auto &[input, e] : in.pull(z, d, w, k)) {
      auto &[x, h, j] = input;
      for (auto &v : grow(r, x, k)) {
        if (!inside(v, end) || !vertical(v, x))
          continue;
        assert(vertical(r, v));
        int first = exchange(r, z, x, v, 3, k);
        if (!first)
          continue;
        for (auto &[output, entry] : m.ranges) {
          auto &[q, b, l] = output;
          if (h != b || l != j || !horizontal(v, q))
            continue;
          int second = transport(r, y, q, v, -2, k);
          if (!second)
            continue;
          auto &u = pass(v, x, q, b, w.substr(1));
          if (!u.any())
            continue;
          const int f = centre(first * second);
          if (m.unpacked) {
            auto X = mm(u, e.E);
            add_run(M, m, X, entry.x, f);
          } else if (m.D.n) {
            addmul(M, m.D.col(entry.x, entry.n), mm(u, e.E), f);
          } else {
            addmul(M.row(entry.x, entry.n), u, e.E, f);
          }
        }
      }
    }
    return M;
  }

  void active(const Shape &s, int a, const Shape &x, int b, int h,
              const Shape &z, int d, int l, const Shape &w, int i, int j,
              int scale, View W, Matrices &dst) {
    if (len(z) < 3 || !W.any())
      return;
    auto &lab = links[a][d];
    auto &ch = interaction(a, d);
    int col = lab.find(b, h, l);
    for (auto &[r, G] : make(s, x, z))
      for (auto &[y, F] : G) {
        const auto &H = pass(r, z, y, d, w);
        if (!H.any())
          continue;
        auto X = mm(W, tr(H));
        if (!X.any())
          continue;
        for (auto &[q, weights] : F) {
          auto [aa, bb] = weights;
          if (!aa && !bb)
            continue;
          int u = degree(q) - degree(s), v = degree(y) - degree(q);
          assert(u <= v);
          int f = centre(scale);
          Shape a2 = v > 1 ? add_one(w, v) : w;
          Shape target = u > 1 ? add_one(a2, u) : a2;
          if (!dst.count(target))
            continue;
          if (u > 1)
            f *= sign(passed(target, u) * (u - 1));
          if (v > 1)
            f *= sign(passed(a2, v) * (v - 1));

          auto &T = ch.first;
          const auto &p = out.layout(target).entry;
          for (int row = 0; row < T.m; row++) {
            int g = centre(
                f * centre((aa - bb) * T[row][col] + bb * ch.second[row][col]));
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
              auto &m0 = out.rest(q, c, a2);
              if (!m0.n)
                continue;
              if (a2[0] == v && !m0.ranges.count({y, d, n}))
                continue;
              auto &data = orders[{target, key, u, v}];
              auto &A = data[{q, c, m * (u > 1)}][{y, d, n}];
              if (!A.m)
                A = Mat(Z.m, Z.n);
              A.view().plus(Z, g);
              continue;
            }
            View M{dst.at(target)[t.x], t.n, t.h, t.h};
            M.plus(Z, g);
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
            if (getenv("DETAIL"))
              printf("route %s %d%d %.2f mem%zu\n", serial(w).c_str(), i, j,
                     now(), active_bytes >> 20);
            for (auto &[r, p] : in.layout(w).entry) {
              if (active_bytes > (size_t(3820) << 20)) {
                for (auto &[z, m] : out.parts)
                  m.tools.clear();
              }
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
            flush(dst);
          }
      }
    assert(orders.empty());
    return dst;
  }
};
