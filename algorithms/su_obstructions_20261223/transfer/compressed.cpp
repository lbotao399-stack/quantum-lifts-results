#include "signed.cpp"
#include <cstdint>

static Mat copy8(int m, int n, const uint8_t *a) {
  Mat X(m, n);
  for (int i = 0; i < m; i++)
    for (int j = 0; j < n; j++)
      X[i][j] = centre(a[size_t(i) * n + j]);
  return X;
}
static void put(uint8_t *p, View M) {
  for (int i = 0; i < M.m; i++)
    for (int j = 0; j < M.n; j++) {
      int x = M[i][j];
      p[size_t(i) * M.n + j] = x < 0 ? x + P : x;
    }
}
extern "C" int rank8(int m, int n, const uint8_t *a) {
  return Factor(copy8(m, n, a)).r;
}
extern "C" void mm8(int a, int b, int c, const uint8_t *x, const uint8_t *y,
                    uint8_t *z) {
  Mat X = copy8(a, b, x), Y = copy8(b, c, y);
  auto R = mm(X, Y);
  put(z, R);
}
// With T stored transposed, columns of L give the left kernel of T.
// Its rows at the free positions form an identity. Apply just the
// pivot block to the previous quotient and add the surviving rows.
extern "C" int step8(int m, int n, int width, const uint8_t *a,
                     const uint8_t *previous, uint8_t *next, int *kept) {
  Factor F(copy8(m, n, a));
  int k = n - F.r;
  assert((int)F.free.size() == k);
  for (int i = 0; i < k; ++i)
    kept[i] = F.free[i];
  if (!F.r || !k)
    return F.r;
  Mat L = F.kernel();
  assert(L.m == n && L.n == k);
  Mat C(k, F.r), D(F.r, width), E(k, width);
  for (int j = 0; j < F.r; j++) {
    auto col = F.cols[j];
    for (int i = 0; i < k; ++i)
      C[i][j] = L[col][i];
    for (int i = 0; i < width; ++i)
      D[j][i] = centre(previous[size_t(col) * width + i]);
  }
  for (int j = 0; j < k; ++j) {
    auto col = F.free[j];
    for (int i = 0; i < width; ++i)
      E[j][i] = centre(previous[size_t(col) * width + i]);
  }
  addmul(E, C, D);
  put(next, E);
  // Check the left kernel directly against the original relation columns.
  Mat check(k, m);
  constexpr int chunk = 512;
  for (int s = 0; s < n; s += chunk) {
    int q = min(n - s, chunk);
    Mat A(k, q), B(q, m);
    for (int j = 0; j < q; ++j) {
      for (int i = 0; i < k; ++i)
        A[i][j] = L[s + j][i];
      for (int i = 0; i < m; ++i)
        B[j][i] = centre(a[size_t(i) * n + s + j]);
    }
    addmul(check, A, B);
  }
  assert(!check.any());
  return F.r;
}
