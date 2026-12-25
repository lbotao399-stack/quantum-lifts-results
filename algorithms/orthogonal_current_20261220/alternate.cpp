// Semistandard hook tableaux and the logarithmic derivative by total degree.
// Use the common rectangular envelope of the six input points.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std;

using V = array<int, 5>;
using Z = __int128_t;
constexpr V bounds{35, 12, 7, 8, 7};
constexpr int entries_count = 36 * 13 * 8 * 9 * 8;
constexpr int last = 47;

int pos(V x) {
  int k = 0;
  for (int i = 0; i < 5; ++i) {
    if (x[i] < 0 || x[i] > bounds[i])
      return -1;
    k = k * (bounds[i] + 1) + x[i];
  }
  return k;
}
V expand(int i) {
  V x;
  for (int j = 4; j >= 0; --j) {
    x[j] = i % (bounds[j] + 1);
    i /= bounds[j] + 1;
  }
  return x;
}
int degree(V x) { return accumulate(x.begin(), x.end(), 0); }
bool fits(const V &x, const V &limit) {
  for (int j = 4; j >= 0; --j)
    if (x[j] > limit[j])
      return false;
  return true;
}

int hook(const V &x, int h) {
  int k = degree(x) - h;
  if (k < 2 || k % 2)
    return 0;
  int t = 0;
  while (!x[t])
    ++t;
  if (t >= 3)
    --t; // If a dot occupies the corner it can reappear in the column.
  // Scalar repeats are forbidden in the column. Dot repeats are
  // forbidden in the row, with the corner included.
  auto check = [&](V row) {
    return *min_element(row.begin(), row.end()) >= 0 &&
           max(row[3], row[4]) <= 1;
  };
  if (!h)
    return check(x);
  int ways = 0;
  for (int a = t + 1; a < 5; a++) {
    auto rem = x;
    rem[a]--;
    if (h == 1)
      ways += check(rem);
    else
      for (int b = a + (a < 3); b < 5; b++) {
        auto row = rem;
        row[b]--;
        ways += check(row);
      }
  }
  return ways;
}

struct Term {
  V x;
  int offset;
  int coeff;
};
int main() {
  vector<array<int, 3>> f(entries_count);
  vector<array<Z, 3>> series(entries_count);
  vector<int> levels[last + 1];
  for (int i = 1; i < entries_count; ++i) {
    auto v = expand(i);
    int n = degree(v);
    if (n > last)
      continue;
    levels[n].push_back(i);
    for (int h = 0; h < 3; h++) {
      if (max(v[3], v[4]) > h + 1)
        continue;
      int m = hook(v, h);
      if (!m)
        continue;
      for (int l = 1; l * n <= last && l * h <= 2; l++) {
        V w = v;
        for (int &u : w)
          u *= l;
        int p = pos(w);
        if (p < 0)
          break;
        int odd = (v[3] + v[4] + h) & 1;
        int s = (odd && l % 2 == 0) ? -1 : 1;
        f[p][l * h] += m * n * s;
      }
    }
  }
  vector<Term> log[3];
  series[0][0] = 1;
  for (int n = 1; n <= last; n++) {
    for (int i : levels[n])
      for (int h = 0; h < 3; h++)
        if (f[i][h])
          log[h].push_back({expand(i), i, f[i][h]});
    for (int i : levels[n]) {
      auto v = expand(i);
      for (int h = 0; h < 3; h++) {
        for (auto &t : log[h])
          if (fits(t.x, v))
            for (int b = 0; b + h < 3; b++)
              series[i][b + h] += t.coeff * series[i - t.offset][b];
      }
      for (auto &z : series[i]) {
        assert(z >= 0 && z % n == 0);
        z /= n;
        assert(z < (Z(1) << 75));
      }
    }
  }
  int a, b, c, s, nrow = 0;
  while (cin >> a >> b >> c >> s) {
    for (int h = 0; h < 3; h++) {
      long long expected;
      cin >> expected;
      auto character = [&](int i, int j, int k) {
        int ix = pos({i, j, k, s, s});
        int next = pos({i, j, k, s + 1, s - 1});
        return (ix < 0 ? 0 : series[ix][h]) - (next < 0 ? 0 : series[next][h]);
      };
      // Multiply by the three positive-root factors.
      Z value = 0;
      for (int i = 0; i <= 1; i++)
        for (int j = 0; j <= 1; j++)
          for (int k = 0; k <= 1; k++)
            value += (1 - 2 * ((i + j + k) & 1)) *
                     character(a - s + i + k, b - s + j - i, c - s - k - j);
      assert(value == expected);
    }
    ++nrow;
  }
  cout << "alternate multiplicities verified " << 3 * nrow << endl;
  assert(nrow == 30);
}
