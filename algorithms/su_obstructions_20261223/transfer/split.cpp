#include "endpoints.hpp"

vector<Shape> targets(const Shape &w) {
  vector<Shape> out;
  int prev = 0;
  for (int b : w)
    if (prev != b) {
      prev = b;
      Shape r = remove_one(w, b);
      for (int i = 1; i <= b / 2; i++) {
        Shape v = r;
        if (i > 1)
          v = add_one(v, i);
        if (b - i > 1)
          v = add_one(v, b - i);
        out.push_back(v);
      }
    }
  return out;
}

const Mat &Splits::first_pair(const Shape &s, int a, const Shape &v, int c,
                              int k) {
  auto [it, added] = doubles.try_emplace({s, a, v, c, k});
  if (added)
    it->second = single2(s, a, v, c, k);
  return it->second;
}
static int choose(int n, int k) {
  int c = 1;
  for (int i = 1; i <= k; i++)
    c = c * (n + 1 - i) / i;
  return c;
}

// A zero-size first matrix denotes the identity on prefix multiplicities.
template <class Visitor>
static void pieces(Splits &op, const Shape &w, const Shape &l, Visitor visit) {
  int b = 0;
  for (int k : w)
    if (multiplicity(w, k) > multiplicity(l, k)) {
      b = k;
      break;
    }
  assert(b);
  Shape r = remove_one(w, b), v = l;
  for (int k : r)
    v = remove_one(v, k);
  int i = len(v) == 2 ? v[0] : 1, j = b - i;
  int f = multiplicity(w, b) * sign(passed(w, b) * (b - 1) + i * (1 + j)) *
          choose(b, i) / (1 + (i == j));
  Shape tmp = l;
  for (int k : v) {
    f *= sign(passed(tmp, k) * (k - 1));
    tmp = remove_one(tmp, k);
  }
  Paths &p = op.paths;
  const auto &lo = p.layout(w).entry;
  const auto &hi = p.layout(l).entry;
  for (auto &[key, src] : lo) {
    auto &[s, a] = key;
    if (i > 1 && !hi.count(key))
      continue;
    map<Head, Mat> bucket;
    for (auto &[head, F] : p.edge(s, a, w, b, false)) {
      if (!F.E.any())
        continue;
      auto &[q, c, k] = head;
      if (b == 2) {
        auto u = hi.find({q, c});
        if (u == hi.end())
          continue;
        auto &A = op.first_pair(s, a, q, c, k);
        if (A.any())
          visit(u->second, src, centre(f), A.view(), F.E.view());
        continue;
      }
      const Local &lab = links[a][c];
      for (auto &[u, e] : split(s, q, i, j)) {
        for (int row = 0; row < lab.B.m; row++) {
          int z = centre(mod(f) * e.first * lab.B[row][k]);
          if (!z)
            continue;
          auto [d, h, g] = lab.steps[row];
          if (i == 1) {
            auto x = hi.find({u, d});
            if (x == hi.end())
              continue;
            const auto &tool = p.edge(u, d, l, j, true);
            auto it = tool.find({q, c, g});
            if (it == tool.end())
              continue;
            auto &C = bucket[{u, d, h}];
            if (!C.m)
              C = Mat(it->second.D.m, F.E.n);
            addmul(C, it->second.D, F.E, z);
          } else {
            const auto &tool = p.edge(s, a, l, i, true);
            auto it = tool.find({u, d, h});
            if (it == tool.end())
              continue;
            const auto &tool2 = p.edge(u, d, remove_one(l, i), j, true);
            auto jt = tool2.find({q, c, g});
            if (jt == tool2.end())
              continue;
            auto &C = bucket[{s, a, -1}];
            if (!C.m)
              C = Mat(it->second.D.m, F.E.n);
            addmul(C, it->second.D, mm(jt->second.D, F.E), z);
          }
        }
      }
    }
    for (auto &[head, C] : bucket)
      if (C.any()) {
        auto &[u, d, h] = head;
        auto x = hi.at({u, d});
        View A{};
        Handle f;
        if (h >= 0) {
          f = one(u, d, which(s, u));
          A = single(f, s, a, d, h);
          if (!A.any())
            continue;
        }
        visit(x, src, 1, A, C.view());
      }
  }
}

void Splits::insert(const Shape &w, const Shape &l, const Vec &cols, View X) {
  if (!X.n || !X.m)
    return;
  assert(X.m == paths.layout(l).size &&
         int(cols.size()) == paths.layout(w).size);
  pieces(*this, w, l, [&](Position dst, Position src, int f, View A, View B) {
    assert((!A.m ? dst.n == src.n : (A.n == src.n && A.m == dst.n)) &&
           B.m == dst.h && B.n == src.h);
    for (int j = 0; j < src.n; j++) {
      int start = src.x + j * B.n;
      for (int i = A.m ? 0 : j; i < (A.m ? A.m : j + 1); i++) {
        int q = A.m ? centre(A[i][j] * f) : f;
        if (!q)
          continue;
        for (int x = 0; x < B.m; x++) {
          auto *a = X[dst.x + i * B.m + x];
          for (int y = 0; y < B.n; y++) {
            int z = cols[start + y];
            if (z >= 0 && B[x][y])
              a[z] = centre(a[z] + q * B[x][y]);
          }
        }
      }
    }
  });
}
void tensor_add(View dst, View src, int f, View A, View B, bool reverse) {
  if (!f || !src.n)
    return;
  Mat At, Bt;
  if (reverse) {
    if (A.m) {
      At = tr(A);
      A = At;
    }
    Bt = tr(B);
    B = Bt;
  }
  int k = src.n, n = src.m / B.n, m = dst.m / B.m;
  assert(k == dst.n && src.m == n * B.n && dst.m == m * B.m);
  assert((!A.m ? m == n : (A.n == n && A.m == m)) && src.ld == k &&
         dst.ld == k);
  if (!src.any())
    return;
  if (!A.m) {
    for (int i = 0; i < m; i++)
      addmul(dst.row(i * B.m, B.m), B, src.row(i * B.n, B.n), f);
  } else if (m * B.n <= n * B.m) {
    Mat t = mm(A, View{src.a, n, B.n * k, B.n * k});
    for (int i = 0; i < m; i++)
      addmul(dst.row(i * B.m, B.m), B, View{t[i], B.n, k, k}, f);
  } else {
    Mat t(n, B.m * k);
    for (int i = 0; i < n; i++)
      addmul(View{t[i], B.m, k, k}, B, src.row(i * B.n, B.n));
    addmul(View{dst.a, m, B.m * k, B.m * k}, A, t, f);
  }
}

// For few active columns move the panel itself. For a wide panel,
// move the identity and perform the last tensor contraction at once.
static inline void sum_into(Mat &dst, View X, int f) {
  if (!dst.m)
    dst = Mat(X.m, X.n);
  dst.view().plus(X, f);
}
static void evaluate_mixed(Splits &op, const Shape &w, const Shape &l, int b,
                           View X, View Y) {
  Shape r = remove_one(w, b), v = l;
  for (int n : r)
    v = remove_one(v, n);
  int i = len(v) == 2 ? v[0] : 1, j = b - i;
  assert(b > 2 && j >= 2);
  int f = multiplicity(w, b) * sign(passed(w, b) * (b - 1) + i * (1 + j)) *
          choose(b, i) / (1 + (i == j));
  Shape tmp = l;
  for (int n : v) {
    f *= sign(passed(tmp, n) * (n - 1));
    tmp = remove_one(tmp, n);
  }
  Paths &p = op.paths;
  auto &lo = p.layout(w).entry;
  auto &hi = p.layout(l).entry;
  int width = X.n;
  for (auto &[key, src] : lo) {
    auto &[s, a] = key;
    if (i > 1 && !hi.count(key))
      continue;
    if (!X.row(src.x, src.size()).any())
      continue;
    int cols = src.n * width;
    bool dense = src.h < cols * 2 && src.h <= 4800;

    Panel lifted;
    if (dense) {
      cols = src.h;
      auto &tab = p.edge(s, a, w, b, false);
      for (auto &[head, m] : tab)
        if (m.E.any())
          lifted.emplace(head, m.E);
    } else {
      Mat Z(src.h, cols);
      for (int n = 0; n < src.n; n++)
        Z.col(n * width, width).assign(X.row(src.x + n * src.h, src.h));
      lifted = expand_edge(p, s, a, w, b, Z);
      Z.clear();
    }
    map<Head, Panel> parts;
    for (auto &[head, W] : lifted) {
      auto &[q, c, k] = head;
      auto &lab = links[a][c];
      for (auto &[u, e] : split(s, q, i, j)) {
        for (int row = 0; row < lab.B.m; row++) {
          int z = centre(mod(f) * e.first * lab.B[row][k]);
          if (!z)
            continue;
          auto [d, h, g] = lab.steps[row];
          if (i == 1 && !hi.count({u, d}))
            continue;
          sum_into(parts[{u, d, h}][{q, c, g}], W, z);
        }
      }
    }
    lifted.clear();
    if (!getenv("CHECK") && dense)
      p.rest(s, a, w).tools.clear();
    Panel combined;
    for (auto &[head, B] : parts) {
      auto &[u, d, h] = head;
      if (i == 1) {
        auto x = hi.at({u, d});
        auto pref = one(u, d, which(s, u));
        auto A = single(pref, s, a, d, h);
        if (!A.any())
          continue;
        Mat M = fold_edge(p, u, d, l, j, B, cols);
        assert(M.m == x.h);
        if (dense) {
          tensor_add(Y.row(x.x, x.size()), X.row(src.x, src.size()), 1, A, M,
                     false);
          B.clear();
          continue;
        }
        Mat block(src.n, x.h * width);
        for (int n = 0; n < src.n; n++)
          View{block[n], x.h, width, width}.assign(M.col(n * width, width));
        addmul(View{Y[x.x], x.n, x.h * width, x.h * width}, A, block);
      } else {
        Mat M = fold_edge(p, u, d, remove_one(l, i), j, B, cols);
        if (M.m)
          combined[head] = std::move(M);
      }
      B.clear();
    }
    if (i > 1) {
      Mat M = fold_edge(p, s, a, l, i, combined, cols);
      auto x = hi.at(key);
      assert(M.m == x.h && src.n == x.n);
      if (dense)
        tensor_add(Y.row(x.x, x.size()), X.row(src.x, src.size()), 1, View{}, M,
                   false);
      else
        for (int n = 0; n < x.n; n++)
          Y.row(x.x + n * x.h, x.h).plus(M.col(n * width, width));
    }
  }
}

void Splits::apply(const Shape &w, const Shape &l, View X, View Y,
                   bool transpose) {
  if (!X.any())
    return;
  Mat test;
  if (!transpose) {
    int b = 0;
    for (int m : w)
      if (multiplicity(w, m) > multiplicity(l, m)) {
        b = m;
        break;
      }
    if (b > 2) {
      if (getenv("CHECK")) {
        test = Mat(Y);
        evaluate_mixed(*this, w, l, b, X, test);
      } else {
        evaluate_mixed(*this, w, l, b, X, Y);
        return;
      }
    }
  }
  pieces(*this, w, l, [&](Position dst, Position src, int f, View A, View B) {
    if (transpose)
      swap(dst, src);
    tensor_add(Y.row(dst.x, dst.size()), X.row(src.x, src.size()), f, A, B,
               transpose);
  });
  if (test.m) {
    for (int a = 0; a < Y.m; a++)
      for (int z = 0; z < Y.n; z++)
        if (Y[a][z] != test[a][z]) {
          printf("mismatch %s %s %d %d %d %d\n", serial(w).c_str(),
                 serial(l).c_str(), a, z, Y[a][z], test[a][z]);
          abort();
        }
  }
}
