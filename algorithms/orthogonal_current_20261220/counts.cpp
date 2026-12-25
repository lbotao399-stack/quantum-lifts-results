// Exact radial multiplicities from stable hooks before imposing the colour
// identities.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <limits>
#include <numeric>
#include <vector>
using namespace std;
using Entry = uint64_t;
using Slots = array<int, 6>; // flavour, dotted, Taylor excess
using Weight = array<int, 3>;
using Wide = __int128_t;

int sign(Weight q) {
  int k = 1;
  for (int i = 0; i < 3; ++i)
    for (int j = i + 1; j < 3; ++j)
      if (q[i] > q[j])
        k = -k;
  return k;
}

int exterior(Slots v, int n, int count = 0) {
  if (v[5] - count < 0)
    return 0;
  if (n == 5)
    return v[3] <= 1 && v[4] <= 1 && v[5] == count ? 1 : 0;
  int r = 0;
  for (int i = 0; i <= min(v[n], n < 3 ? 1 : v[5] - count); i++) {
    auto t = v;
    t[n] -= i;
    r += exterior(t, n + 1, count + i);
  }
  return r;
}

int hook(Slots v) {
  int n = accumulate(v.begin(), v.begin() + 5, 0) - v[5];
  if (n < 2 || n % 2)
    return 0;
  int r = 0;
  for (int i = 0; i <= v[5]; i++) {
    auto w = v;
    w[5] -= i;
    r += (1 - 2 * (i % 2)) * exterior(w, 0);
  }
  assert(r >= 0);
  return r;
}

void population(vector<Entry> &p, Slots limit, Slots x, int i, int off,
                int step, int m, bool odd) {
  if (i > 0) {
    int stride = step / (limit[i] + 1);
    for (int j = x[i]; j <= limit[i]; j++) {
      int q = odd ? limit[i] + x[i] - j : j;
      population(p, limit, x, i - 1, off + q * stride, stride, m, odd);
    }
  } else {
    for (int j = x[0]; j <= limit[0]; j++) {
      int t = off + (odd ? limit[0] + x[0] - j : j);
      assert(p[t] <= numeric_limits<Entry>::max() - p[t - m]);
      p[t] += p[t - m];
    }
  }
}

void count(int a, int b, int c) {
  Slots limit{a + 2, b + 1, c, c + 1, c, 2};
  int len = 1;
  for (int v : limit)
    len *= v + 1;
  auto index = [&](Slots x) {
    int t = 0;
    for (int i = 5; i >= 0; --i) {
      if (x[i] < 0)
        return -1;
      assert(x[i] <= limit[i]);
      t = t * (limit[i] + 1) + x[i];
    }
    return t;
  };
  vector<Entry> p(len, 0);
  p[0] = 1;
  // Divide the calculation by excess. Only the rectangle dominating
  // at least one requested multiplicity is necessary.
  for (int e = 0; e <= 2; ++e)
    for (int i = 0; i <= limit[0]; i++)
      for (int j = 0; j <= limit[1]; j++)
        for (int k = 0; k <= limit[2]; k++)
          for (int l = 0; l <= min(limit[3], 1 + e); l++)
            for (int u = 0; u <= min(limit[4], 1 + e); u++) {
              if (i + j + k + l + u > a + b + c)
                continue;
              Slots x{i, j, k, l, u, e};
              int h = hook(x);
              if (!h)
                continue;
              int m = index(x);
              assert(m > 0);
              bool odd = (l + u + e) % 2;
              for (int copy = 0; copy < h; ++copy)
                population(p, limit, x, 5, 0, len, m, odd);
            }
  for (int s = 0; s <= c; ++s) {
    cout << a << " " << b << " " << c << " " << s;
    for (int e = 0; e < 3; ++e) {
      Wide z = 0;
      Weight perm{0, 1, 2};
      do {
        for (int w = 0; w <= min(1, s); w++) {
          int ix = index({a - s + perm[0], b - s - 1 + perm[1],
                          c - s - 2 + perm[2], s + w, s - w, e});
          if (ix >= 0)
            z += Wide(sign(perm) * (1 - 2 * w)) * p[ix];
        }
      } while (next_permutation(perm.begin(), perm.end()));
      assert(z >= 0 && z <= numeric_limits<Entry>::max());
      cout << " " << Entry(z);
    }
    cout << endl;
  }
}
int main() {
  count(3, 3, 3);
  count(7, 3, 3);
  count(5, 5, 3);
  count(33, 7, 3);
  count(31, 9, 5);
  count(29, 11, 7);
}
