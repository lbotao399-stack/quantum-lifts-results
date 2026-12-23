#pragma once
#include "endpoints.hpp"
#include "slots.cpp"
#include <array>
#include <fstream>
// Both paths use the signed three- or four-colour multiplicities.
// An exposed active pair applies the five types in COMPONENTS.md.
using PathsState = map<Shape, int>;
static Shape erase_three(Shape z) {
  assert(len(z) == 3);
  for (auto &i : z)
    --i;
  while (!z.empty() && !z.back())
    z.pop_back();
  return z;
}
#include "exchange.hpp"
static int incoming(const Shape &s, const Shape &x, const Shape &z,
                    const Shape &r) {
  if (!vertical(s, r))
    return 0;
  return coeff(input_state(lift(s, x, z, true, true)),
               lift(s, r, z, true, true), false);
}
static int outgoing(const Shape &s, const Shape &r, const Shape &y,
                    const Shape &v) {
  int n = degree(r) - degree(s), a = degree(v) - degree(s) - 1;
  PathsState q = input_state(lift(s, r, y, true, false));
  for (int k = n - 1; k >= 0; k--)
    adjacent(q, s, k);
  for (int k = n; k > a; k--)
    adjacent(q, s, k);
  return coeff(q, lift(s, v, y, true, true), false);
}
static int prefactor(int i, int j, int a) {
  if (i == 1 && j == 2)
    return 1;
  if (i == 1 && j == 3)
    return -1;
  if (i == 2 && j == 2)
    return 2;
  if (i == 2 && j == 3)
    return a == 0 ? 1 : -2;
  assert(i == 3 && j == 3);
  return a == 0 ? -1 : -3;
}

static void add_run(View dest, const Rest &z, View A, int first, int f) {
  for (const auto &[key, group] : z.blocks) {
    const auto &small = *group.core;
    Vec which;
    for (int i = 0; i < int(group.where.size()); i++) {
      int at = group.where[i] - first;
      if (at >= 0 && at < A.m) {
        assert(at + group.width <= A.m);
        which.push_back(i);
      }
    }
    if (which.empty())
      continue;
    if (!small.D.m) {
      for (int i : which)
        dest.row(group.offset + i * group.width, group.width)
            .plus(A.row(group.where[i] - first, group.width), f);
      continue;
    }
    Mat X(which.size(), A.n * group.width);
    for (int i = 0; i < X.m; i++) {
      View sub{X[i], group.width, A.n, A.n};
      sub.assign(A.row(group.where[which[i]] - first, group.width));
    }
    assert(dest.ld == dest.n);
    View V{dest[group.offset], small.n, X.n, X.n};
    addmul(V, select_cols(small.D, which), X, f);
  }
}
struct Fan {
  Paths &in, &out;
  vector<int> cas;
  map<Pair, pair<Mat, Mat>> channels;
  map<tuple<Shape, Shape, int, Shape>, Mat> store;
  map<Shape, vector<Shape>> ys;
  Fan(Paths &H, Paths &V, istream &is) : in(H), out(V), cas(nodes.size()) {
    for (int &v : cas)
      assert(is >> v);
    assert((unitary == 3 || unitary == 4) && cas[2] == unitary * unitary &&
           cas[3] == cas[2]);
  }
  // K for equal output sizes and (1+T)K for unequal sizes.
  const pair<Mat, Mat> &interaction(int a, int c) {
    auto [it, added] = channels.try_emplace({a, c});
    if (!added)
      return it->second;
    Local &l = links[a][c];
    int n = l.T.m;
    Mat A(n, n), K(n, n);
    assert(n);
    for (int k = 0; k < n; k++) {
      A[k][k] = centre(cas[get<0>(l.steps[k])] - cas[a] - cas[2]);
      K[k][k] = centre(cas[c] - cas[a] - 2 * cas[2] - A[k][k]);
    }
    addmul(K, l.T, mm(A, l.T), -1);
    Mat T = mm(l.T, K);
    assert(T.buf == mm(K, l.T).buf);
    Mat KP(K);
    KP.view().plus(T);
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
  const Mat &pass(const Shape &z, const Shape &y, int d, const Shape &w) {
    auto [it, add] = store.try_emplace({z, y, d, w});
    Mat &M = it->second;
    if (!add)
      return M;
    Shape r = erase_three(z);
    assert(horizontal(r, y) && degree(y) == degree(r) + 2);
    M = Mat(out.rest(y, d, w).n, in.rest(z, d, w).n);
    if (!M.m || !M.n)
      return M;
    if (w.empty()) {
      assert(M.m == 1 && M.n == 1 && z == in.t && y == out.t);
      M[0][0] = 1;
      return M;
    }
    int k = w[0];

    auto &m = out.rest(y, d, w);
    const auto &left = in.pull(z, d, w, k);
    for (auto &[input, e] : left) {
      auto &[x, h, j] = input;
      Shape v = erase_three(x);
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
        const auto &u = pass(x, q, b, w.substr(1));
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
    return M;
  }

  // W is the input with both edges exposed. Its rows are all
  // prefix coordinates and the spectator-tail index varies fastest.
  void active(const Shape &s, int a, const Shape &x, int b, int h,
              const Shape &z, int d, int l, const Shape &w, int i, int j,
              int scale, View W, Matrices &dst) {
    if (len(z) != 3 || !W.any())
      return;
    Shape r = erase_three(z);
    int pre = incoming(s, x, z, r);
    if (!pre)
      return;
    assert(degree(r) - degree(s) == i + j - 3);
    auto &lab = links[a][d];
    auto &ch = interaction(a, d);
    int col = lab.find(b, h, l);
    for (auto &y : options(r)) {
      const Mat &E = pass(z, y, d, w);
      if (!E.any())
        continue;
      Mat X = mm(W, tr(E));
      if (!X.any())
        continue;
      int surplus = i + j - 3;
      for (int left = 0; 2 * left <= surplus; left++) {
        int u = left + 1, v = surplus - left + 1;
        int f = centre(pre * scale * prefactor(i, j, left));
        Shape a2 = v > 1 ? add_one(w, v) : w;
        Shape target = u > 1 ? add_one(a2, u) : a2;
        if (!dst.count(target))
          continue;
        if (u > 1)
          f *= sign(passed(target, u) * (u - 1));
        if (v > 1)
          f *= sign(passed(a2, v) * (v - 1));
        auto &T = u == v ? ch.first : ch.second;
        const auto &p = out.layout(target).entry;
        for (auto &q : grow(s, y, u)) {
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
  }

  map<tuple<Shape, Key, int, int>, map<Head, Panel>> orders;
  void flush(Matrices &dst) {
    for (auto &[signature, requests] : orders) {
      auto &[target, key, u, v] = signature;
      auto &[s, a] = key;
      Shape a2 = u == 1 ? target : remove_one(target, u);
      const Position t = out.layout(target).entry.at(key);
      View M{dst.at(target)[t.x], t.n, t.h, t.h};
      Panel both;
      for (auto &[head, data] : requests) {
        auto &[q, c, h] = head;
        for (auto &[sub, A] : data)
          A = tr(A);
        Mat X = fold_edge(out, q, c, a2, v, data, t.n);
        data.clear();
        if (u == 1) {
          assert(q == s && a == c);
          M.plus(tr(X));
        } else if (X.any()) {
          both.emplace(head, std::move(X));
        }
      }
      if (!both.empty())
        M.plus(tr(fold_edge(out, s, a, target, u, both, t.n)));
      if (active_bytes > (size_t(3650) << 20)) {
        for (auto &[k, m] : out.parts)
          m.tools.clear();
      }
    }
    orders.clear();
  }
  Matrices run(const Matrices &src, int Y, int filter = 0) {
    auto dst = zeros(out.spaces(Y), 1);
    for (auto &[w, C] : src)
      if (C.any()) {
        int singles = Y - len(w);
        for (int i = 1; i <= 3; i++)
          for (int j = max(i, 2); j <= 3; j++) {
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
                  if (len(z) != 3)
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
                    if (len(z) != 3)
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
