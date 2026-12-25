#pragma once
#include "flow.hpp"
using TripleRoutes = map<Shape, map<pair<Shape, Shape>, int>>;
using Colour3 = array<int, 5>;
using Colour2 = array<int, 3>;
struct Direct : Fan {
  Shape inlet, middle;
  int normalization;
  // Each array gives the order of the original letters and the adjacent swaps
  // in that order.
  const vector<Vec> permutations = {{}, {0}, {1}, {0, 1}, {1, 0}, {0, 1, 0}};
  map<Pair, Mat> collapses;
  map<tuple<int, int, Colour3, int>, map<Colour2, int>> factors;
  map<tuple<Shape, Shape, Shape, Shape>, array<TripleRoutes, 6>> tableaux;
  map<tuple<Shape, Shape, Shape, int, Shape>, Mat> joint;
  Direct(Paths &s, Paths &v, istream &is) : Fan(s, v, is) {
    assert(len(s.t) == 3 && s.t[2] >= 4);
    inlet = erase_three(erase_three(s.t));
    middle = inlet + char(2);
    assert(v.t == middle + char(2));
    normalization = 2 * cas[2];
    for (int r = 0; r < 3; r++) {
      int u = inlet[r] - r;
      for (int w : {-3, -2})
        normalization =
            centre(normalization * centre((w - u - 1) * inv(w - u)));
    }
  }
  // Invert the bracket transpose on its image. Check the extension
  // on the full two-edge space, including every repeated path.
  const Mat &collapse(int a, int d) {
    auto [it, fresh] = collapses.try_emplace({a, d});
    auto &Z = it->second;
    if (!fresh)
      return Z;
    auto &L = links[a][d];
    auto &B = L.B;
    assert(B.n && B.m);
    auto &K = interaction(a, d).first;
    Mat A = mm(L.T, K);
    A.view().plus(K, -1);
    A = scale(std::move(A), inv(2 * cas[2]));
    Factor F{Mat(B)};
    assert(F.r == B.n);
    F.rows.resize(B.n);
    Z = mm(invert(select_rows(B, F.rows)), select_rows(A, F.rows));
    assert(mm(B, Z).buf == A.buf && mm(Z, B).view().isId());
    return Z;
  }
  const map<Colour2, int> &paths(int a, int d, Colour3 key, int route) {
    auto [it, fresh] = factors.try_emplace({a, d, key, route});
    auto &result = it->second;
    if (!fresh)
      return result;
    map<Colour3, int> old{{key, 1}};
    for (int s : permutations[route]) {
      map<Colour3, int> next;
      for (auto &[p, f] : old)
        if (f) {
          auto [b, c, i, j, k] = p;
          auto &L = s ? links[b][d] : links[a][c];
          int col = s ? L.find(c, j, k) : L.find(b, i, j);
          for (int r = 0; r < L.T.m; r++)
            if (L.T[r][col]) {
              auto [e, h, l] = L.steps[r];
              int &v =
                  next[s ? Colour3{b, e, i, h, l} : Colour3{e, c, h, l, k}];
              v = centre(v + f * L.T[r][col]);
            }
        }
      old.swap(next);
    }
    for (auto &[p, f] : old)
      if (f) {
        auto [b, c, i, j, k] = p;
        auto &L = links[a][c];
        int col = L.find(b, i, j);
        auto &K = interaction(a, c).first;
        for (int r = 0; r < K.m; r++)
          if (K[r][col]) {
            auto [e, h, l] = L.steps[r];
            if (!nodes[e].count(d))
              continue;
            auto &A = collapse(e, d);
            int w = links[e][d].find(c, l, k);
            for (int g = 0; g < A.m; g++)
              if (A[g][w]) {
                auto &v = result[{e, h, g}];
                v = centre(v + f * K[r][col] * int(A[g][w]));
              }
          }
      }
    return result;
  }
  const array<TripleRoutes, 6> &make(const Shape &s, const Shape &x,
                                     const Shape &v, const Shape &z) {
    auto [it, fresh] = tableaux.try_emplace({s, x, v, z});
    auto &R = it->second;
    if (!fresh || len(z) != 3 || z[2] < 2)
      return R;
    Shape t = erase_three(z), r = erase_three(t);
    if (!inside(s, r))
      return R;
    int n = degree(r) - degree(s);
    assert(n >= 0 && n <= 3);
    int i = degree(x) - degree(s), j = degree(v) - degree(x),
        k = degree(z) - degree(v);
    assert(1 <= i && i <= j && j <= k && k <= 3);
    int m = (i == 2) + (j == 2) + (k == 2);
    PathsState data;
    for (auto &[p, g] : lift(s, x, v, true, true))
      for (auto &[u, f] : strip(v, z, true))
        data[p + u] = centre(g.first * f.first);
    for (int route = 0; route < 6; route++) {
      Vec edges = {0, i, i + j, i + j + k}, idx = series(3), order;
      int epsilon = sign(m * (m - 1) / 2);
      for (int h : permutations[route]) {
        auto L = idx[h], H = idx[h + 1];
        epsilon *=
            sign((edges[L + 1] - edges[L] - 1) * (edges[H + 1] - edges[H] - 1));
        swap(idx[h], idx[h + 1]);
      }
      for (int h : idx)
        add_interval(order, edges[h], edges[h + 1]);
      int l0 = edges[idx[0] + 1] - edges[idx[0]],
          l1 = edges[idx[1] + 1] - edges[idx[1]],
          l2 = edges[idx[2] + 1] - edges[idx[2]];
      int weight = centre(epsilon * choose_small(l0, n) *
                          choose_small(l1, 3 - l2) * inv(12));
      PathsState input = data;
      reorder(input, s, order);
      auto g = contract(contract(input, t, z, n + 3), r, t, n);
      if (g.empty())
        continue;
      for (auto &u : options(r)) {
        if (!inside(u, middle))
          continue;
        auto a = insert_strip(g, r, u, false);
        for (auto &y : options(u)) {
          auto b = insert_strip(a, u, y, false);
          for (int left = 0; left <= n; left++) {
            auto result = b;
            Vec perm{n, n + 2};
            add_interval(perm, 0, left);
            perm.push_back(n + 1);
            perm.push_back(n + 3);
            add_interval(perm, left, n);
            reorder(result, s, perm);
            int w = centre(weight * sign(n * left) * choose_small(n, left));
            for (auto &q : grow(s, y, left + 2))
              if (vertical(q, y)) {
                int f = coeff(result, lift(s, q, y, true, true), false);
                if (f)
                  R[route][u][{y, q}] = centre(f * w);
              }
          }
        }
      }
    }
    return R;
  }
  const Mat &pass(const Shape &z, const Shape &u, const Shape &y, int d,
                  const Shape &w) {
    auto [it, fresh] = joint.try_emplace({z, u, y, d, w});
    auto &A = it->second;
    if (!fresh)
      return A;
    Shape t = erase_three(z), r = erase_three(t);
    assert(horizontal(r, u) && horizontal(u, y));
    auto &M = out.rest(y, d, w);
    A = Mat(M.n, in.rest(z, d, w).n);
    if (!A.m || !A.n)
      return A;
    if (w.empty()) {
      assert(z == in.t && y == out.t && A.m == 1 && A.n == 1);
      A[0][0] = int(u == middle);
      return A;
    }
    int h = w[0];
    for (auto &[key, e] : in.pull(z, d, w, h)) {
      auto &[x, c, i] = key;
      Shape b = erase_three(x), v = erase_three(b);
      int first =
          centre(exchange(t, z, x, b, 3, h) * exchange(r, t, b, v, 3, h));
      if (!first)
        continue;
      for (auto &p : grow(u, middle, h))
        if (horizontal(v, p)) {
          int g = centre(first * transport(r, u, p, v, -2, h));
          if (!g)
            continue;
          for (auto &[dst, j] : M.ranges) {
            auto &[q, m, o] = dst;
            if (m != c || o != i || !horizontal(p, q))
              continue;
            int f = centre(g * transport(u, y, q, p, -2, h));
            if (!f)
              continue;
            const auto &D = pass(x, p, q, c, w.substr(1));
            if (!D.any())
              continue;
            if (M.unpacked) {
              auto X = mm(D, e.E);
              add_run(A, M, X, j.x, f);
            } else if (M.D.n)
              addmul(A, M.D.col(j.x, j.n), mm(D, e.E), f);
            else
              addmul(A.row(j.x, j.n), D, e.E, f);
          }
        }
    }
    return A;
  }
  void active(const Shape &s, int a, const Shape &x, const Shape &v,
              const Shape &z, int d, Colour3 key, const Shape &w, int f, View W,
              Matrices &dst) {
    if (len(z) != 3 || z[2] < 2 || !W.any())
      return;
    auto &ts = make(s, x, v, z);
    const auto &lab = links[a][d];
    for (int route = 0; route < 6; route++)
      if (!ts[route].empty()) {
        auto &colors = paths(a, d, key, route);
        if (colors.empty())
          continue;
        for (auto &[u, G] : ts[route])
          for (auto &[Y, weights] : G) {
            auto &[y, q] = Y;
            const auto &E = pass(z, u, y, d, w);
            if (!E.any())
              continue;
            int left = degree(q) - degree(s), right = degree(y) - degree(q);
            assert(left >= 2 && right >= 2);
            auto next = add_one(w, right), target = add_one(next, left);
            if (!dst.count(target) || !out.layout(target).entry.count({s, a}))
              continue;
            int epsilon = sign(passed(next, right) * (right - 1) +
                               passed(target, left) * (left - 1));
            auto A = mm(W, tr(E));
            if (!A.any())
              continue;
            int p = centre(epsilon * f * weights);
            for (auto &[col, z0] : colors)
              if (z0) {
                auto [b, i, j] = col;
                assert(lab.find(b, i, j) >= 0);
                auto &m = out.rest(q, b, next);
                if (!m.n ||
                    (next.front() == right && !m.ranges.count({y, d, j})))
                  continue;
                auto &Z =
                    orders[{target, {s, a}, left, right}][{q, b, i}][{y, d, j}];
                if (!Z.m)
                  Z = Mat(A.m, A.n);
                Z.view().plus(A, centre(z0 * p));
              }
          }
      }
  }
  Matrices run(const Matrices &src, int Y) {
    auto dst = zeros(out.spaces(Y - 1), 1);
    for (auto &[w, C] : src)
      if (C.any()) {
        for (int i = 1; i <= 3; i++)
          for (int j = max(2, i); j <= 3; j++)
            for (int k = j; k <= 3; k++) {
              if (i + j + k < 6)
                continue;
              int n = 1, epsilon = 0;
              Shape rem = w;
              for (int l : {i, j, k}) {
                n *= l == 1 ? Y - len(w) : multiplicity(rem, l);
                if (!n)
                  break;
                if (l > 1) {
                  epsilon += passed(rem, l) * (l - 1);
                  rem = remove_one(rem, l);
                }
              }
              if (!n)
                continue;
              n /= i == k ? 6 : (i == j || j == k ? 2 : 1);
              n = centre(n * sign(epsilon) * normalization);
              Shape v2 = add_one(rem, k), v1 = add_one(v2, j);
              if (getenv("DETAIL"))
                printf("route %s %d%d%d %.3f mem%zu\n", serial(w).c_str(), i, j,
                       k, now(), active_bytes >> 20);
              for (auto &[item, p] : in.layout(w).entry) {
                auto &[u, e] = item;
                View M{C[p.x], p.n, p.h, p.h};
                if (!M.any())
                  continue;
                auto step = [&](const Shape &s, int a, const Shape &x, int b,
                                int h, int factor, View V) {
                  if (!V.any())
                    return;
                  for (auto &[second, W] : in.pull(x, b, v1, j)) {
                    auto &[v, c, l] = second;
                    Mat R = mm(V, tr(W.E));
                    if (!R.any())
                      continue;
                    for (auto &[third, U] : in.pull(v, c, v2, k)) {
                      auto &[z, d, o] = third;
                      if (len(z) < 3 || z[2] < 2)
                        continue;
                      Mat B = mm(R, tr(U.E));
                      active(s, a, x, v, z, d, Colour3{b, c, h, l, o}, rem,
                             factor, B, dst);
                    }
                  }
                };
                if (i == 1) {
                  for (int l : corners(u)) {
                    Shape s = drop(u, l);
                    auto P = one(u, e, l);
                    int z = centre(mod(ntab(s) * inv(ntab(u))) * n);
                    for (auto [a, h, offset, len] : index1(s, e).choices) {
                      auto F = mm(P->E.row(offset, len), M);
                      step(s, a, u, e, h, z, F);
                    }
                  }
                } else {
                  for (auto &[first, Z] : in.pull(u, e, w, i)) {
                    auto &[x, b, h] = first;
                    auto V = mm(M, tr(Z.E));
                    step(u, e, x, b, h, n, V);
                  }
                }
              }
              flush(dst);
            }
      }
    return dst;
  }
};
