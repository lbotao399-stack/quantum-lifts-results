#pragma once
#include "slots.cpp"
#include "rank.hpp"
#include <fstream>

#ifndef OVER_RATIONALS
using Q = int;
using Coeffs = vector<int>;
#endif
// The modular and rational calculations use the same defining trace.
map<Pair, Mat> metric;
Q coupling[4];
void readMetric() {
  std::ifstream input("metric");
  input >> coupling[2] >> coupling[3];
  int i, j, d;
  Q v;
  while (input >> i && i >= 0) {
    input >> j >> d;
    Mat a(d, d);
    for (auto &x : a.buf) {
      input >> v;
      x = centre(v);
    }
    assert(a.buf == tr(a).buf && Factor(Mat(a)).r == d);
    metric.emplace(Pair{i, j}, std::move(a));
  }
  assert(input && i == -1);
}

// Taylor path norm relative to row reading on the child.
Q lastnorm(const Shape &s, int row) {
  Q z = 1;
  for (int k = row + 1; k < len(s); k++)
    for (int l = 0; l < s[k]; l++) {
      int r = width(s, row) - row - l + k;
      assert(r > 1);
      z = mod(z * mod((r - 1) * inv(r + 1)));
    }
  return z;
}
Q blocknorm(const Shape &s, const Shape &t) {
  auto &branches = strip(s, t, true);
  Q z = 0;
  for (auto &[w, value] : branches) {
    Shape v = s;
    v.resize(len(t));
    Q q = 1;
    for (int i : w) {
      q = centre(q * lastnorm(v, i));
      v[i]++;
    }
    assert(v == t);
    z = centre(z + mod(q * value.first * value.first));
  }
  assert(z);
  return z;
}
const Mat &singlenorm(const Shape &t, int b) {
  static map<Key, Mat> memo;
  auto [it, fresh] = memo.try_emplace(Key{t, b});
  Mat &G = it->second;
  if (!fresh)
    return G;
  int n = dim(t, b);
  assert(n);
  if (!len(t)) {
    assert(!b && n == 1);
    G = eye(n);
    return G;
  }
  for (int row : corners(t)) {
    auto s = drop(t, row);
    auto &index = index1(s, b);
    Mat a(index.size, index.size);
    Q f = lastnorm(s, row);
    for (auto [i, h, x, k] : index.choices) {
      const Mat &edge = metric.at({i, b});
      auto &C = singlenorm(s, i);
      assert(k == C.m);
      for (int j = 0; j < edge.n; j++) {
        int y = index.find(i, j);
        a.sub(x, y, k, k).plus(C, mod(f * edge[h][j]));
      }
    }
    auto ptr = one(t, b, row);
    Mat x = mm(tr(ptr->E), a), y = mm(x, ptr->E);
    assert(x.buf == mm(y, ptr->D).buf);
    if (!G.n)
      G = y;
    assert(y.buf == G.buf);
  }
  assert(G.m == n && tr(G).buf == G.buf && Factor(Mat(G)).r == n);
  return G;
}
struct Wick {
  Paths &p;
  map<TailKey, Mat> memo;
  Wick(Paths &p) : p(p) {}
  const Mat &tailnorm(const Shape &s, int a, const Shape &w) {
    auto [it, fresh] = memo.try_emplace(TailKey{s, a, w});
    Mat &G = it->second;
    if (!fresh)
      return G;
    auto &r = p.rest(s, a, w);
    assert(r.n);
    if (!len(w)) {
      assert(s == p.t && a == p.goal && r.n == 1);
      return G = eye(1);
    }
    int n = r.E.m ? r.E.m : r.n;
    Mat v(n, n);
    for (auto &[head, block] : r.ranges) {
      auto &[u, b, h] = head;
      auto &edge = metric.at({a, b});
      Q f = blocknorm(s, u);
      auto &Y = tailnorm(u, b, w.substr(1));
      int k = Y.m;
      assert(block.n == k);
      for (int j = 0; j < edge.n; j++) {
        int y = r.ranges.at({u, b, j}).x;
        v.sub(block.x, y, k, k).plus(Y, mod(f * edge[h][j]));
      }
    }
    if (!r.E.m)
      G = std::move(v);
    else {
      Mat X = mm(tr(r.E), v);
      G = mm(X, r.E);
      assert(X.buf == mm(G, r.D).buf);
    }
    assert(G.m == r.n && G.buf == tr(G).buf && Factor(Mat(G)).r == r.n);
    return G;
  }
  Mat weight(const Dims &d, View v) {
    Mat M(v.m, v.n);
    int x = 0;
    for (auto &[w, n] : d) {
      for (auto &[key, a] : p.layout(w).entry) {
        auto &[s, b] = key;
        Q u = inv(ntab(s));
        for (int i = 1; i <= degree(s); i++)
          u = mod(i * u);
        for (int i : w) {
          for (int j = 1; j < i; j++)
            u = mod(j * j * u);
          u = mod(i * u);
        }
        for (int i = 0; i < len(w); i++) {
          int r = 1;
          for (int j = i - 1; j >= 0 && w[j] == w[i]; j--)
            r++;
          u = mod(r * u);
        }
        auto &C = singlenorm(s, b);
        auto &T = tailnorm(s, b, w);
        assert(u && a.n == C.n && a.h == T.n);
        tensor_add(M.row(x + a.x, a.size()), v.row(x + a.x, a.size()), u, C, T);
      }
      x += n;
    }
    assert(x == v.m);
    return M;
  }
};
