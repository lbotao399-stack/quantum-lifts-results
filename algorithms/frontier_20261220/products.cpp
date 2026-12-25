#include "tail.hpp"

// Insert a basic invariant of row length d, or append one slot by
// translation (d=1). Only multiplication by a cubic changes the
// charge-conjugation character in the folded frame.
struct Cup {
  Paths &L;
  Paths &R;
  int d, k, odd;
  map<tuple<Shape, Shape, int, Shape>, Mat> spectator;
  map<tuple<Shape, Shape, int>, Mat> prefix;
  Cup(Paths &l, Paths &r, int n, int j)
      : L(l), R(r), d(n), k(j), odd(fold && n > 1 && n % 2) {
    assert(parent(L.goal, odd) == R.goal);
  }
  int twist(int a, int b, int i, int j) const {
    if (!odd)
      return i == j;
    return nodes[a].twist[b][j][i];
  }
  const Mat &send(const Shape &s, const Shape &r, int a, const Shape &w) {
    auto [it, added] = spectator.try_emplace({s, r, a, w});
    Mat &M = it->second;
    if (!added)
      return M;
    int aa = parent(a, odd);
    M = Mat(R.rest(r, aa, w).n, L.rest(s, a, w).n);
    if (!M.m || !M.n)
      return M;
    if (w.empty()) {
      assert(M.m == 1 && M.n == 1);
      M[0][0] = 1;
      return M;
    }
    for (auto &[i, f] : L.pull(s, a, w, w[0])) {
      auto &[u, b, h] = i;
      for (auto &[j, g] : R.pull(r, aa, w, w[0])) {
        auto &[v, c, l] = j;
        if (parent(b, odd) != c || !horizontal(u, v))
          continue;
        int x = twist(a, b, h, l);
        if (!x)
          continue;
        int z = x * transport(s, r, v, u, -d, w[0]);
        if (z)
          addmul(M, g.D, mm(send(u, v, b, w.substr(1)), f.E), z);
      }
    }
    return M;
  }
  const Mat &pure(const Shape &s, const Shape &v, int a) {
    auto [it, added] = prefix.try_emplace({s, v, a});
    Mat &M = it->second;
    if (!added)
      return M;
    int aa = parent(a, odd);
    M = Mat(dim(v, aa), dim(s, a));
    if (s.empty()) {
      assert(a == 0 && len(v) == 1 && M.n == 1 && k < M.m);
      M[k][0] = 1;
      return M;
    }
    int i = corners(s).front();
    Shape l = drop(s, i);
    auto X = one(s, a, i);
    for (int j : corners(v)) {
      Shape r = drop(v, j);
      if (!horizontal(l, r))
        continue;
      int f = transport(l, r, v, s, -d, 1);
      if (!f)
        continue;
      auto Y = one(v, aa, j);
      for (auto [b, h, x, n] : index1(l, a).choices) {
        int bb = parent(b, odd);
        if (!dim(r, bb))
          continue;
        auto tmp = mm(pure(l, r, b), X->E.row(x, n));
        for (int u = 0; u < nodes[bb].count(aa); u++) {
          int z = f * twist(b, a, h, u);
          if (z)
            addmul(M, single(Y, r, bb, aa, u), tmp, z);
        }
      }
    }
    return M;
  }

  void run(const Matrices &src, Matrices &dst) {
    for (auto &[w, X] : src)
      for (auto &[key, a0] : L.layout(w).entry) {
        auto &[s, a] = key;
        View input = X.row(a0.x, a0.size());
        if (!input.any())
          continue;
        auto emit = [&](const Shape &v, Position q, int z, View U, View T) {
          tensor_add(dst.at(v).row(q.x, q.size()), input, z, U, T);
        };
        if (d > 1) {
          if (!dst.count(w))
            continue;
          for (auto &[p, b0] : R.layout(w).entry) {
            auto &[q, b] = p;
            if (b != parent(a, odd) || !horizontal(s, q))
              continue;
            auto &V = send(s, q, a, w);
            if (V.any())
              emit(w, b0, 1, pure(s, q, a), V);
          }
          continue;
        }
        Shape v = add_one(w, 2);
        if (!s.empty() && dst.count(v)) {
          const auto &target = R.layout(v).entry;
          for (int i : corners(s)) {
            Shape l = drop(s, i);
            auto x = one(s, a, i);
            int weight = mod(ntab(l) * inv(ntab(s))) * degree(s);
            for (auto [b, h, r, n] : index1(l, a).choices) {
              auto it = target.find({l, b});
              if (it == target.end())
                continue;
              for (auto &[head, f] : R.pull(l, b, v, 2)) {
                auto &[q, c, g] = head;
                if (c != a || h != g || !vertical(s, q))
                  continue;
                int m = split(l, q, 1, 1).at(s).second;
                auto &T = send(s, q, a, w);
                if (m && T.any())
                  emit(v, it->second, mod(weight * m), x->E.row(r, n),
                       mm(f.D, T));
              }
            }
          }
        }
        int prev = 0;
        for (int i : w)
          if (prev != i) {
            prev = i;
            Shape r = remove_one(w, i), u = add_one(r, i + 1);
            if (!dst.count(u))
              continue;
            auto &idx = R.layout(u).entry;
            auto target = idx.find(key);
            if (target == idx.end())
              continue;
            auto b0 = target->second;
            int z = sign(passed(w, i) * (i - 1) + passed(u, i + 1) * i) *
                    multiplicity(w, i);
            Mat V(b0.h, a0.h);
            for (auto &[head, g] : L.pull(s, a, w, i)) {
              auto &[p, b, h] = head;
              for (auto &[out, F] : R.pull(s, a, u, i + 1)) {
                auto &[q, c, k] = out;
                if (c != b || k != h || !vertical(p, q))
                  continue;
                int f = split(s, q, i, 1).at(p).second;
                auto &H = send(p, q, b, r);
                if (f && H.any())
                  addmul(V, F.D, mm(H, g.E), f);
              }
            }
            if (V.any())
              emit(u, b0, z, View{}, V);
          }
      }
  }
};
void multiply(Paths &input, Paths &output, int y, int kind, int k,
              const Matrices &src, Matrices &dst) {
  assert(degree(output.t) - degree(input.t) == kind);
  Cup(input, output, kind, k).run(src, dst);
}
