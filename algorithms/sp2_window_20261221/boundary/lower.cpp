#include "rank.hpp"
#include <iostream>
// Remove one slot from a packet (Euler lowering), or two slots
// with one reinserted (the off-diagonal quadratic vector field).
struct Lower {
  Paths &I, &O;
  Shape goal;
  int kind;
  map<tuple<Shape, Shape, Shape, int, Shape>, Mat> cache;
  const Mat &pass(const Shape &x, const Shape &m, const Shape &z, int b,
                  const Shape &w) {
    auto [it, fresh] = cache.try_emplace({x, m, z, b, w});
    auto &M = it->second;
    if (!fresh)
      return M;
    M = Mat(O.rest(z, b, w).n, I.rest(x, b, w).n);
    if (!M.m || !M.n)
      return M;
    if (w.empty()) {
      assert(x == I.t && z == O.t);
      M[0][0] = goal.empty() || goal == m;
      return M;
    }
    int k = w[0];
    for (auto &[e, F] : I.pull(x, b, w, k)) {
      auto &[xx, d, h] = e;
      for (auto &n : grow(m, xx, k)) {
        if (!vertical(n, xx) || !inside(n, O.t))
          continue;
        int r = exchange(m, x, xx, n, kind, k);
        if (!r)
          continue;
        for (auto &[p, G] : O.pull(z, b, w, k)) {
          auto &[zz, c, j] = p;
          if (c != d || h != j || !vertical(n, zz))
            continue;
          int s = kind == 1 ? int(n == zz) : transport(m, z, zz, n, 1, k);
          if (!s)
            continue;
          auto &N = pass(xx, n, zz, d, w.substr(1));
          if (N.any())
            addmul(M, G.D, mm(N, F.E), r * s);
        }
      }
    }
    return M;
  }
  // Right contraction on exterior packets. Expose the selected colour
  // before any spectators, then restore the packet order.
  Mat project(const Mat &V, int y) {
    Mat R(size_of(O.spaces(y)), V.n);
    for (int j = 0; j < V.n; j++) {
      auto Z = zeros(O.spaces(y), 1);
      auto src = scatter(V.col(j, 1), I.spaces(y));
      for (auto &[w, B] : src)
        if (B.any()) {
          int last = 0;
          for (int k : w)
            if (k != last) {
              last = k;
              Shape rem = remove_one(w, k);
              Shape target = k == 2 ? rem : add_one(rem, k - 1);
              if (!Z.count(target))
                continue;
              auto &layout = O.layout(target).entry;
              int f = sign(passed(w, k) * (k - 1) +
                           (k == 2 ? 0 : passed(target, k - 1) * (k - 2))) *
                      k * (k - 1) * multiplicity(w, k);
              for (auto &[key, q] : I.layout(w).entry) {
                auto &[s, a] = key;
                View X{B[q.x], q.n, q.h, q.h};
                if (!X.any())
                  continue;
                for (auto &[edge, F] : I.pull(s, a, w, k)) {
                  auto &[x, b, h] = edge;
                  Mat Y = mm(X, tr(F.E));
                  if (!Y.any())
                    continue;
                  for (auto &[m, c] : split(s, x, k - kind, kind)) {
                    int g = centre(f * c.first);
                    auto act = [&](const Shape &z, const Mat *D) {
                      if (!vertical(m, z) || !vertical(s, z))
                        return;
                      int r = kind == 1 ? int(m == z)
                                        : split(s, z, k - 2, 1).at(m).second;
                      if (!r)
                        return;
                      auto &A = pass(x, m, z, b, rem);
                      if (!A.any())
                        return;
                      auto M = mm(Y, tr(A));
                      if (D)
                        M = mm(M, tr(*D));
                      else
                        M = mm(single(one(z, b, which(s, z)), s, a, b, h), M);
                      auto position = layout.at(D ? key : Key{z, b});
                      View Z0{Z.at(target)[position.x], position.n, position.h,
                              position.h};
                      Z0.plus(M, g * r);
                    };
                    if (k == 2) {
                      for (auto &z : grow(s, O.t, 1))
                        if (layout.count({z, b}))
                          act(z, nullptr);
                    } else if (layout.count(key)) {
                      for (auto &[edge2, G] : O.pull(s, a, target, k - 1)) {
                        auto &[z, b1, h1] = edge2;
                        if (b1 == b && h1 == h)
                          act(z, &G.D);
                      }
                    }
                  }
                }
              }
            }
        }
      R.col(j, 1).assign(gather(Z));
    }
    return R;
  }
};
Shape code(string t) {
  for (auto &x : t)
    x -= 64;
  return t;
}
Mat path(bool second) {
  auto sh = [&](string s) {
    auto t = code(s);
    if (second) {
      for (int i = 0; i < 3; i++)
        --t[i];
      t.insert(t.begin() + 3, 2);
    }
    return t;
  };
  Paths L(sh("DCC"), 0);
  Splits op(L);
  int y = 8 - second;
  auto M = dense(op, L.spaces(y - 1), L.spaces(y));
  auto K = Factor(dense(op, L.spaces(y), L.spaces(y + 1))).kernel();
  auto F = Factor(hcat(M, K));
  int rank = second ? 67 : 103;
  assert(F.r == rank + 1 && F.cols[rank] >= M.n);
  auto x = scatter(K.col(F.cols[rank] - M.n, 1), L.spaces(y));
  Mat V;
  for (string t : {"DDD", "DDCA"}) {
    auto state = x;
    vector<string> r = {"DCC", "DDC", t, "DDDB"};
    for (int i = 1; i <= 3; i++) {
      Paths a(sh(r[i - 1]), 0), b(sh(r[i]), 0);
      int k = degree(b.t) - degree(a.t);
      auto B = zeros(b.spaces(y + (i == 3 ? 2 : 0)), 1);
      multiply(a, b, y, k, 0, state, B);
      state = std::move(B);
    }
    if (!V.n)
      V = gather(state);
    else
      V = hcat(V, gather(state));
  }
  return V;
}
Mat lower(Paths &I, Mat &V, int y, string target, string mid, int rank) {
  Paths O(code(target), 0);
  Splits op(O);
  Lower L{I, O, code(mid), mid.empty() ? 1 : 2, {}};
  auto X = L.project(V, y);
  cout << P << " " << serial(I.t) << " to " << target << " cochain rank "
       << Factor(Mat(X)).r << " incoming " << rank << endl;
  closed(op, scatter(X, O.spaces(y)), O.spaces(y + 1));
  auto B = dense(op, O.spaces(y - 1), O.spaces(y));
  auto F = Factor(hcat(B, X));
  int n = F.r - rank;
  assert(n == 1);
  auto M = mm(tr(Factor(tr(B)).kernel()), X);
  Factor T{Mat(M)};
  assert(T.r == n && M.m == X.m - rank);
  auto K = select_rows(M, Vec(T.rows.begin(), T.rows.begin() + n));
  for (int i = 0; i < n; i++)
    cout << T.rows[i] << " " << int(K[i][0]) << " " << int(K[i][1]) << endl;
  return K;
}
int main(int argc, char **argv) {
  read_tables(argv[1]);
  for (bool alt : {true, false}) {
    auto V = path(alt);
    Paths I(code(alt ? "CCCBB" : "DDDB"), 0);
    int y = 10 - alt;
    Splits op(I);
    closed(op, scatter(V, I.spaces(y)), I.spaces(y + 1));
    auto A = lower(I, V, y, alt ? "CCBBB" : "DDCB", "", alt ? 1489 : 4754);
    auto B = lower(I, V, y, alt ? "DCBBA" : "EDCA", alt ? "CCBBA" : "DDCA",
                   alt ? 4787 : 6214);
    auto rank = Factor(hcat(tr(A), tr(B))).r;
    int det = mod(A[0][0] * B[0][1] - A[0][1] * B[0][0]);
    if (det < 0)
      det += P;
    cout << "rank " << rank << " determinant " << det << endl;
    assert(rank == 2 &&
           det == (P == 251 ? (alt ? 134 : 130) : (alt ? 214 : 124)));
  }
}
