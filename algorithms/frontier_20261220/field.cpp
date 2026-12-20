#include "field.hpp"
// CBLAS row-major, no transpose. Do not opt into reduced precision.
extern "C" void cblas_sgemm(int, int, int, int, int, int, float, const float *,
                            int, const float *, int, float, float *, int);
int P = 251;
double operations = 0;
bool View::any() const {
  for (int i = 0; i < m; i++)
    for (int j = 0; j < n; j++)
      if ((*this)[i][j])
        return true;
  return false;
}
bool View::isId() const {
  if (m != n)
    return false;
  for (int i = 0; i < m; i++)
    for (int j = 0; j < n; j++)
      if ((*this)[i][j] != (i == j))
        return false;
  return true;
}
void View::setId() const {
  assert(m == n);
  for (int i = 0; i < m; i++) {
    fill_n((*this)[i], n, 0);
    (*this)[i][i] = 1;
  }
}
void View::assign(View b) const {
  assert(m == b.m && n == b.n);
  for (int i = 0; i < m; i++)
    copy_n(b[i], n, (*this)[i]);
}
void View::plus(View b, int q) const {
  assert(m == b.m && n == b.n);
  q = mod(q);
  for (int i = 0; i < m; i++)
    for (int j = 0; j < n; j++)
      (*this)[i][j] = centre((*this)[i][j] + q * b[i][j]);
}
Mat tr(View a) {
  Mat m(a.n, a.m);
  for (int u = 0; u < a.m; u += 48)
    for (int j = 0; j < a.n; j++)
      for (int i = u; i < min(a.m, u + 48); i++)
        m[j][i] = a[i][j];
  return m;
}
Mat select_rows(View a, const Vec &x) {
  Mat m(x.size(), a.n);
  for (int i = 0; i < m.m; i++)
    copy_n(a[x[i]], a.n, m[i]);
  return m;
}
Mat select_cols(View a, const Vec &x) {
  Mat m(a.m, x.size());
  for (int i = 0; i < m.m; i++)
    for (int j = 0; j < m.n; j++)
      m[i][j] = a[i][x[j]];
  return m;
}
Mat hcat(View a, View b) {
  assert(a.m == b.m);
  Mat c(a.m, a.n + b.n);
  c.col(0, a.n).assign(a);
  c.col(a.n, b.n).assign(b);
  return c;
}
static inline float reduce1(float x, float p) {
  float y = x - nearbyintf(x * (1.f / p)) * p;
  y = y > p / 2 ? y - p : y;
  return y < -p / 2 ? y + p : y;
}
static void small(View c, View a, View b, int f) {
  // Reduce only a completed accumulator. Its absolute value before
  // the final scalar is <= 1024 * 125^2.
  alignas(64) int x[128];
  for (int i = 0; i < c.m; i++) {
    for (int j = 0; j < c.n; j += 128) {
      int n = min(128, c.n - j);
      fill_n(x, n, 0);
      for (int k = 0; k < a.n; k++) {
        int u = a[i][k];
        if (u)
          for (int l = 0; l < n; l++)
            x[l] += u * b[k][j + l];
      }
      for (int l = 0; l < n; l++)
        c[i][j + l] = centre(c[i][j + l] + f * mod(x[l]));
    }
  }
}
void addmul(View c, View a, View b, int factor) {
  assert(a.m == c.m && b.n == c.n && a.n == b.m);
  const int m = c.m, n = c.n, k = a.n;
  factor = mod(factor);
  if (!m || !n || !k || !factor)
    return;
  operations += 2. * m * n * k;
  if (k <= 1024 && (Int(m) * n * k <= 3500 || min(m, n) <= 1 || k <= 2)) {
    small(c, a, b, factor);
    return;
  }
  // Centered input, at most 1024 signed products before reduction.
  constexpr int block = 1024, tile = 1536;
  const int M = min(tile, m), N = min(tile, n), K = min(block, k);
  static Buffer<float> mem(tile * (2 * block + tile));
  float *u = mem.data(), *v = u + M * K, *w = v + N * K;
  float p = P;
  int sg = (factor == 1 || factor == -1) ? factor : 1;
  for (int x = 0; x < m; x += M)
    for (int y = 0; y < n; y += N) {
      int h = min(M, m - x), l = min(N, n - y);
      for (int i = 0; i < h; i++)
        for (int j = 0; j < l; j++)
          w[i * l + j] = c[i + x][j + y];
      for (int z = 0; z < k; z += K) {
        int q = min(K, k - z);
        if (factor == sg) {
          for (int i = 0; i < h; i++)
            for (int j = 0; j < q; j++)
              u[i * q + j] = a[i + x][j + z];
        } else {
          for (int i = 0; i < h; i++)
            for (int j = 0; j < q; j++)
              u[i * q + j] = centre(factor * a[i + x][j + z]);
        }
        for (int i = 0; i < q; i++)
          for (int j = 0; j < l; j++)
            v[i * l + j] = b[i + z][j + y];
        cblas_sgemm(101, 111, 111, h, l, q, sg, u, q, v, l, 1, w, l);
        for (int i = 0; i < h * l; i++)
          w[i] = reduce1(w[i], p);
      }
      for (int i = 0; i < h; i++)
        for (int j = 0; j < l; j++)
          c[i + x][j + y] = int(w[i * l + j]);
    }
}
// In place triangular left solve. For the small panels delay modular
// reduction until the pivot row becomes final.
static void solve(View t, View x, bool lower, bool unit) {
  int n = x.m;
  assert(t.n == n && t.m == n);
  if (!x.n || !n)
    return;
  if (n > 64) {
    int a = n / 2, b = n - a;
    if (lower) {
      solve(t.sub(0, 0, a, a), x.row(0, a), true, unit);
      addmul(x.row(a, b), t.sub(a, 0, b, a), x.row(0, a), -1);
      solve(t.sub(a, a, b, b), x.row(a, b), true, unit);
    } else {
      solve(t.sub(a, a, b, b), x.row(a, b), false, unit);
      addmul(x.row(0, a), t.sub(0, a, a, b), x.row(a, b), -1);
      solve(t.sub(0, 0, a, a), x.row(0, a), false, unit);
    }
    return;
  }
  const int block = min(320, x.n);
  static Vec mem(64 * 320);
  for (int z = 0; z < x.n; z += block) {
    int l = min(block, x.n - z);
    for (int i = 0; i < n; i++)
      for (int j = 0; j < l; j++)
        mem[i * l + j] = x[i][z + j];
    for (int k = 0; k < n; k++) {
      int i = lower ? k : n - 1 - k;
      int f = unit ? 1 : inv(t[i][i]);
      int *b = mem.data() + i * l;
      for (int j = 0; j < l; j++)
        x[i][z + j] = b[j] = centre(f * b[j]);
      for (int h = lower ? i + 1 : 0; h < (lower ? n : i); h++) {
        int q = t[h][i];
        if (q)
          for (int j = 0; j < l; j++)
            mem[h * l + j] -= q * b[j];
      }
    }
  }
}
static Mat triangle(const Factor &f, int start, int n, bool low,
                    bool transpose) {
  Mat t(n, n);
  for (int i = 0; i < n; i++)
    for (int j = 0; j < n; j++) {
      int a = transpose ? j : i, b = transpose ? i : j;
      if ((a > b) == low)
        t[i][j] = f.A[start + a][f.cols[start + b]];
      else if (low && a == b)
        t[i][j] = 1;
    }
  return t;
}
Mat Factor::lower(bool trans) const {
  return triangle(*this, 0, r, true, trans);
}
Mat Factor::upper(bool trans) const {
  return triangle(*this, 0, r, false, trans);
}

void Factor::panel(int i, int j, int h, int w, bool sample) {
  // Rows [i,i+h), columns [j,j+w). Swap complete rows, retaining
  // all earlier multipliers. The pivot columns need not be consecutive.
  if (!h || !w)
    return;
  assert(i == int(cols.size()));
  if (sample && w > 96 && w <= 768 && h >= w * 2 + 48) {
    int top = w + 16;
    Mat save(A.sub(i, j, top, w));
    Vec old(rows.begin() + i, rows.begin() + i + top);
    panel(i, j, top, w, false);
    if (int(cols.size()) == i + w) {
      Mat u = triangle(*this, i, w, false, true);
      for (int x = top; x < h; x += 1536) {
        View tail = A.sub(i + x, j, min(1536, h - x), w);
        Mat t = tr(tail);
        solve(u, t, true, false);
        tail.assign(tr(t));
      }
      return;
    }
    // A failed leading sample is never taken as an upper rank bound.
    // Restore the sample, including the ordering outside the panel.
    A.sub(i, j, top, w).assign(save);
    for (int z = 0; z < top; z++) {
      int a = z;
      while (rows[i + a] != old[z]) {
        ++a;
        assert(a < top);
      }
      if (a == z)
        continue;
      swap(rows[i + a], rows[i + z]);
      swap_ranges(A[i + a], A[i + a] + j, A[i + z]);
      swap_ranges(A[i + a] + j + w, A[i + a] + A.n, A[i + z] + j + w);
    }
    cols.resize(i);
  }
  if (w > 56) {
    int a = w / 2;
    panel(i, j, h, a, sample);
    int r = int(cols.size()) - i;
    if (r) {
      Mat l = triangle(*this, i, r, true, false);
      auto v = A.sub(i, j + a, r, w - a);
      solve(l, v, true, true);
      l.clear();
      for (int x = r; x < h; x += 1536) {
        int m = min(1536, h - x);
        Mat lower(m, r);
        if (cols.back() - cols[i] == r - 1)
          lower.view().assign(A.sub(i + x, cols[i], m, r));
        else
          for (int z = 0; z < m; z++)
            for (int t = 0; t < r; t++)
              lower[z][t] = A[i + x + z][cols[i + t]];
        addmul(A.sub(i + x, j + a, m, w - a), lower, v, -1);
      }
    }
    panel(i + r, j + a, h - r, w - a, sample);
    return;
  }
  static Buffer<int> tmp;
  if (int(tmp.size()) < h * w)
    tmp.resize(h * w);
  for (int a = 0; a < h; a++)
    for (int b = 0; b < w; b++)
      tmp[a * w + b] = A[i + a][j + b];
  int k = 0;
  for (int b = 0; b < w && k < h; b++) {
    int l = k;
    while (l < h && !mod(tmp[l * w + b])) {
      tmp[l * w + b] = 0;
      ++l;
    }
    if (l == h)
      continue;
    if (l != k) {
      swap_ranges(tmp.data() + l * w, tmp.data() + (l + 1) * w,
                  tmp.data() + k * w);
      swap_ranges(A[i + l], A[i + l] + A.n, A[i + k]);
      swap(rows[i + l], rows[i + k]);
    }
    cols.push_back(j + b);
    int *u = tmp.data() + k * w;
    for (int t = b; t < w; t++)
      u[t] = centre(u[t]);
    int f = inv(u[b]);
    for (int a = k + 1; a < h; a++) {
      int *v = tmp.data() + a * w;
      int q = v[b] = centre(f * v[b]);
      if (q)
        for (int t = b + 1; t < w; t++)
          v[t] -= q * u[t];
    }
    ++k;
  }
  for (int a = 0; a < h; a++)
    for (int b = 0; b < w; b++)
      A[i + a][j + b] = centre(tmp[a * w + b]);
}
Factor::Factor(Mat &&base) : A(std::move(base)), rows(series(A.m)) {
  // Keep large solve and gather temporaries bounded by a panel.
  for (int j = 0; j < A.n && int(cols.size()) < A.m; j += 1280) {
    int h = cols.size(), w = min(1280, A.n - j);
    panel(h, j, A.m - h, w, true);
    int r = cols.size() - h;
    int tail = A.n - j - w;
    if (!r || !tail)
      continue;
    Mat L = triangle(*this, h, r, true, false);
    View u = A.sub(h, j + w, r, tail);
    solve(L, u, true, true);
    for (int x = h + r; x < A.m; x += 1536) {
      int m = min(1536, A.m - x);
      Mat l(m, r);
      if (cols.back() - cols[h] == r - 1)
        l.view().assign(A.sub(x, cols[h], m, r));
      else
        for (int z = 0; z < m; z++)
          for (int t = 0; t < r; t++)
            l[z][t] = A[x + z][cols[h + t]];
      addmul(A.sub(x, j + w, m, tail), l, u, -1);
    }
  }
  r = cols.size();
  int a = 0;
  for (int j = 0; j < A.n; j++)
    if (a < r && cols[a] == j)
      ++a;
    else
      free.push_back(j);
  assert(a == r);
}
Mat Factor::kernel() const {
  int k = free.size();
  Mat x(A.n, k);
  if (!k)
    return x;
  for (int j = 0; j < k; j++)
    x[free[j]][j] = 1;
  // U has zeros to the left of a pivot, including nonpivot columns.
  for (int e = r; e > 0;) {
    int n = min(1280, e), s = e - n;
    Mat y(n, k);
    for (int i = 0; i < n; i++)
      for (int j = 0; j < k; j++)
        if (free[j] > cols[s + i])
          y[i][j] = -A[s + i][free[j]];
    for (int j = e; j < r; j += 1280) {
      int m = min(1280, r - j);
      Mat u(n, m), v(m, k);
      for (int i = 0; i < n; i++)
        for (int l = 0; l < m; l++)
          u[i][l] = A[s + i][cols[j + l]];
      for (int i = 0; i < m; i++)
        copy_n(x[cols[j + i]], k, v[i]);
      addmul(y, u, v, -1);
    }
    solve(triangle(*this, s, n, false, false), y, false, false);
    for (int i = 0; i < n; i++)
      copy_n(y[i], k, x[cols[s + i]]);
    e = s;
  }
  return x;
}
Mat Factor::dual(View seed, View B) const {
  assert(seed.m == A.m - r && B.m == r && B.n == seed.n);
  int k = B.n;
  Mat Y(A.m, k);
  Y.row(0, r).assign(B);
  Y.row(r, A.m - r).assign(seed);
  // U^t Z=B. Then L^t Y=[Z;seed].
  for (int s = 0; s < r; s += 1280) {
    int n = min(1280, r - s);
    for (int j = 0; j < s; j += 1280) {
      int m = min(1280, s - j);
      Mat t(n, m);
      for (int a = 0; a < n; a++)
        for (int b = 0; b < m; b++)
          t[a][b] = A[j + b][cols[s + a]];
      addmul(Y.row(s, n), t, Y.row(j, m), -1);
    }
    solve(triangle(*this, s, n, false, true), Y.row(s, n), true, false);
  }
  for (int e = r; e > 0;) {
    int n = min(1280, e), s = e - n;
    for (int j = e; j < A.m; j += 1280) {
      int m = min(1280, A.m - j);
      Mat t(n, m);
      for (int b = 0; b < m; b++)
        for (int a = 0; a < n; a++)
          t[a][b] = A[j + b][cols[s + a]];
      addmul(Y.row(s, n), t, Y.row(j, m), -1);
    }
    solve(triangle(*this, s, n, true, true), Y.row(s, n), false, true);
    e = s;
  }
  Mat out(A.m, k);
  for (int i = 0; i < A.m; i++)
    copy_n(Y[i], k, out[rows[i]]);
  return out;
}
Mat Factor::inverse() const {
  assert(r == A.m && r == A.n);
  return tr(dual(Mat(0, r), eye(r)));
}
