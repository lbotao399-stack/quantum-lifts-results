#pragma once
#include <gmpxx.h>
#include <fstream>
#include <iostream>
#include <vector>
#include <sys/mman.h>
#include <algorithm>
#include <cmath>
#include <numeric>
#include <memory>
#include <utility>
#include <cassert>
#include <cstdint>
#include <cstdio>
namespace prime {
#include "pivot/field.cpp"
}
using namespace std;
using Q = mpq_class;
using Coeffs = vector<Q>;
using ScalarPair = pair<Q, Q>;
using Vec = vector<int>;
using Int = ptrdiff_t;
using byte1 = Q;
template <class T> using Buffer = vector<T>;
const int P = 0;
Q mod(const Q &a) { return a; }
Q centre(const Q &a) { return a; }
Q inv(const Q &a) {
  assert(a != 0);
  return 1 / a;
}
Vec series(int n) { return prime::series(n); }
int residue(const Q &x) {
  if (x == 0)
    return 0;
  int a = mpz_fdiv_ui(x.get_num_mpz_t(), 251);
  int b = mpz_fdiv_ui(x.get_den_mpz_t(), 251);
  assert(b);
  return prime::centre(a * prime::inv(b));
}
#include "small.hpp"

void addmul(View c, View a, View b, const Q &f) {
  assert(a.m == c.m && b.n == c.n && a.n == b.m);
  if (f == 0)
    return;
  for (int i = 0; i < a.m; i++)
    for (int k = 0; k < a.n; k++)
      if (a[i][k] != 0) {
        Q v = f * a[i][k];
        for (int j = 0; j < b.n; j++)
          if (b[k][j] != 0)
            c[i][j] += v * b[k][j];
      }
}
prime::Mat reduced(View A) {
  prime::Mat t(A.m, A.n);
  for (int i = 0; i < t.m; i++)
    for (int j = 0; j < t.n; j++)
      t[i][j] = residue(A[i][j]);
  return t;
}

Mat invert(Mat a) {
  int n = a.n;
  assert(a.m == n);
  Mat b = eye(n);
  for (int j = 0; j < n; j++) {
    int h = j;
    while (h < n && a[h][j] == 0)
      h++;
    assert(h < n);
    if (h != j) {
      swap_ranges(a[h], a[h] + n, a[j]);
      swap_ranges(b[h], b[h] + n, b[j]);
    }
    Q d = inv(a[j][j]);
    for (int l = j + 1; l < n; l++)
      if (a[j][l] != 0)
        a[j][l] *= d;
    for (int l = 0; l < n; l++)
      if (b[j][l] != 0)
        b[j][l] *= d;
    for (int i = 0; i < n; i++)
      if (i != j && a[i][j] != 0) {
        Q q = a[i][j];
        for (int l = j + 1; l < n; l++)
          if (a[j][l] != 0)
            a[i][l] -= q * a[j][l];
        for (int l = 0; l < n; l++)
          if (b[j][l] != 0)
            b[i][l] -= q * b[j][l];
      }
  }
  return b;
}
// The finite-field factorization chooses a minor. Every actual kernel,
// inverse and adjoint equation is evaluated in Q.
struct Factor {
  Mat A;
  Vec rows, cols, free;
  int r = 0;
  Factor() = default;
  explicit Factor(Mat &&a) : A(std::move(a)) {
    prime::Factor p(reduced(A));
    r = p.r;
    rows = p.rows;
    cols = p.cols;
    free = p.free;
  }
  Mat minor_inverse() const {
    auto T =
        select_cols(select_rows(A, Vec(rows.begin(), rows.begin() + r)), cols);
    auto R = invert(T);
    assert(mm(R, T).view().isId());
    return R;
  }
  Mat kernel() const {
    int n = free.size();
    Mat C(A.n, n);
    for (int j = 0; j < n; j++)
      C[free[j]][j] = 1;
    auto S =
        select_cols(select_rows(A, Vec(rows.begin(), rows.begin() + r)), free);
    auto U = mm(minor_inverse(), S);
    for (int i = 0; i < r; i++)
      C.row(cols[i], 1).plus(U.row(i, 1), -1);
    assert(!mm(A, C).any());
    return C;
  }
  Mat dual(View seed, View B) const {
    int n = A.m - r;
    assert(seed.isId() && seed.n == n && !B.any());
    Mat C(A.m, n);
    for (int i = 0; i < n; i++)
      C[rows[r + i]][i] = 1;
    auto S =
        select_cols(select_rows(A, Vec(rows.begin() + r, rows.end())), cols);
    auto U = tr(mm(S, minor_inverse()));
    for (int i = 0; i < r; i++)
      C.row(rows[i], 1).plus(U.row(i, 1), -1);
    assert(!mm(tr(C), A).any());
    return C;
  }
};
