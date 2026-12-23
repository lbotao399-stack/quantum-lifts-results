#pragma once
#include "streamcup.hpp"
// Expose two old slots as a vertical pair, return one new slot.
// The common Taylor type has two fewer slots than the input.
struct Quadratic {
  Paths &L, &R;
  Shape core;
  using Step = tuple<Shape, Shape, Shape, int, Shape>;
  map<Step, Mat> saved;
  using Stages = vector<pair<Shape, int>>;
  map<tuple<Shape, Shape, Shape, Shape, Shape>, Stages> routes;
  const Stages &route(const Shape &s, const Shape &x, const Shape &z,
                      const Shape &y, const Shape &t, int j) {
    auto [it, fresh] = routes.try_emplace({s, x, z, y, t});
    auto &ans = it->second;
    if (!fresh)
      return ans;
    for (auto &r : grow(s, core, j)) {
      if (!vertical(s, r) || !vertical(r, z) || !vertical(r, t))
        continue;
      int f = centre(exchange(s, x, z, r, 2, j) * transport(s, y, t, r, 1, j));
      if (f)
        ans.emplace_back(r, f);
    }
    return ans;
  }
  const Mat &send(const Shape &s, const Shape &x, const Shape &y, int a,
                  const Shape &w) {
    auto [it, fresh] = saved.try_emplace({s, x, y, a, w});
    auto &M = it->second;
    if (!fresh)
      return M;
    M = Mat(R.rest(y, a, w).n, L.rest(x, a, w).n);
    if (!M.n || !M.m)
      return M;
    if (w.empty()) {
      assert(M.m == 1 && M.n == 1 && s == core);
      M[0][0] = 1;
      return M;
    }
    for (auto &[key, f] : L.pull(x, a, w, w[0])) {
      auto &[z, b, h] = key;
      for (auto &[next, g] : R.pull(y, a, w, w[0])) {
        auto &[t, c, l] = next;
        if (b != c || l != h)
          continue;
        for (auto &[r, k] : route(s, x, z, y, t, w[0])) {
          auto &A = send(r, z, t, b, w.substr(1));
          if (A.m && A.n)
            addmul(M, g.D, mm(A, f.E), k);
        }
      }
    }
    return M;
  }
  Mat walk(const Shape &s, const Shape &x, const Shape &y, int a,
           const Shape &w, View X) {
    int m = R.rest(y, a, w).n;
    if (!X.m || !m || !X.any())
      return Mat(m, X.n);
    if (w.empty() || max(X.m, m) <= 650)
      return mm(send(s, x, y, a, w), X);
    int j = w[0];
    Panel q;
    auto heads = expand_edge(L, x, a, w, j, X);
    for (auto &[key, F] : heads) {
      if (!F.any())
        continue;
      auto &[z, b, h] = key;
      for (auto &[next, _] : R.rest(y, a, w).ranges) {
        auto &[t, c, l] = next;
        if (b != c || h != l)
          continue;
        for (auto &[r, k] : route(s, x, z, y, t, j))
          StreamCup::accumulate(q, next, walk(r, z, t, b, w.substr(1), F), k);
      }
    }
    return fold_edge(R, y, a, w, j, q, X.n);
  }
  void run(const Matrices &src, Matrices &dst) {
    assert(vertical(core, L.t) && vertical(core, R.t) &&
           degree(core) + 2 == degree(L.t) && degree(core) + 1 == degree(R.t));
    for (auto &[w, X] : src) {
      if (!X.any())
        continue;
      if (getenv("DETAIL"))
        printf("lower %s %s t%.1f mem%zu\n", serial(core).c_str(),
               serial(w).c_str(), now(), active_bytes >> 20);
      int prev = 0;
      for (int i : w)
        if (prev != i) {
          prev = i;
          Shape rem = remove_one(w, i);
          Shape target = i == 2 ? rem : add_one(rem, i - 1);
          if (!dst.count(target))
            continue;
          auto &idx = R.layout(target).entry;
          int f = sign(passed(w, i) * (i - 1) +
                       (i == 2 ? 0 : passed(target, i - 1) * (i - 2))) *
                  multiplicity(w, i) * i * (i - 1);
          for (auto &[key, H] : L.layout(w).entry) {
            auto &[s, a] = key;
            if (!inside(s, core) || !X.row(H.x, H.size()).any() ||
                (i > 2 && !idx.count(key)))
              continue;
            Mat A = StreamCup::pack(X.row(H.x, H.size()), H);
            Panel q;
            for (auto &[head, F] : expand_edge(L, s, a, w, i, A)) {
              auto &[x, b, h] = head;
              if (!F.any())
                continue;
              for (auto &r : grow(s, core, i - 2)) {
                if (!vertical(s, r) || !vertical(r, x))
                  continue;
                int k = i > 2 ? split(s, x, i - 2, 2).at(r).first : 1;
                for (auto &y : grow(s, R.t, i - 1)) {
                  if (!vertical(s, y) || !vertical(r, y) ||
                      !R.rest(y, b, rem).n)
                    continue;
                  if (i == 2 && !idx.count({y, b}))
                    continue;
                  int p = i > 2 ? split(s, y, i - 2, 1).at(r).second : 1;
                  StreamCup::accumulate(q, {y, b, h}, walk(r, x, y, b, rem, F),
                                        centre(k * p));
                }
              }
            }
            if (q.empty())
              continue;
            auto &Y = dst.at(target);
            if (i == 2)
              for (auto &[mark, B] : q) {
                auto &[y, b, h] = mark;
                auto g = one(y, b, which(s, y));
                auto P = idx.at({y, b});
                assert(B.m == P.h);
                Mat Z(H.n, B.m * X.n);
                for (int k = 0; k < H.n; k++)
                  View{Z[k], B.m, X.n, X.n}.assign(B.col(k * X.n, X.n));
                addmul(View{Y[P.x], P.n, P.h * X.n, P.h * X.n},
                       single(g, s, a, b, h), Z, centre(f));
              }
            else
              StreamCup::emit(Y, idx.at(key),
                              fold_edge(R, s, a, target, i - 1, q, A.n), f);
            if (active_bytes > (size_t(540) << 20))
              saved.clear();
          }
        }
      if (active_bytes > (size_t(960) << 20)) {
        for (auto &[_, a] : L.parts)
          a.tools.clear();
        for (auto &[_, a] : R.parts)
          a.tools.clear();
        saved.clear();
      }
    }
  }
};
