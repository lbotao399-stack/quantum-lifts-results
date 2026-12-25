#include "tail.hpp"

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
  // Retain the exact sum by destination and common prefix operator.
  // Never keep an incomplete entry when the cache is full.
  pair<Shape, Shape> id{w, l};
  if (b > 2) {
    auto row = op.cache.find(id);
    if (row != op.cache.end()) {
      for (auto &q : row->second)
        visit(q.dst, q.src, 1, q.prefix.view(), q.tail.view());
      return;
    }
  }
  vector<Splits::Packet> packets;
  bool storing = b > 2;
  size_t bytes = 0;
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
    for (auto &[head, F] : p.pull(s, a, w, b)) {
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
            const auto &tool = p.pull(u, d, l, j);
            auto it = tool.find({q, c, g});
            if (it == tool.end())
              continue;
            auto &C = bucket[{u, d, h}];
            if (!C.m)
              C = Mat(it->second.D.m, F.E.n);
            addmul(C, it->second.D, F.E, z);
          } else {
            const auto &tool = p.pull(s, a, l, i);
            auto it = tool.find({u, d, h});
            if (it == tool.end())
              continue;
            const auto &tool2 = p.pull(u, d, remove_one(l, i), j);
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
        if (storing) {
          bytes += size_t(A.m) * A.n + C.size();
          if (bytes + op.bytes > (size_t(160) << 20)) {
            packets.clear();
            storing = false;
          } else
            packets.push_back({x, src, Mat(A), std::move(C)});
        }
      }
  }
  if (storing) {
    op.cache.emplace(id, std::move(packets));
    op.bytes += bytes;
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
void Splits::apply(const Shape &w, const Shape &l, View X, View Y,
                   bool transpose) {
  if (!X.any())
    return;
  pieces(*this, w, l, [&](Position dst, Position src, int f, View A, View B) {
    if (transpose)
      swap(dst, src);
    tensor_add(Y.row(dst.x, dst.size()), X.row(src.x, src.size()), f, A, B,
               transpose);
  });
}
