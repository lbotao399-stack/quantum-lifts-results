// Compact characters through excess one by the exact logarithmic derivative.
// Positive terminal weights have even slot degree. Cache only sorted inputs.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <string>
using namespace std;
using Z = __int128_t;
using V = array<int, 5>;
static Z memo[28][27][26][21][17];
int assigned;
int total(V v) { return accumulate(v.begin(), v.end(), 0); }

V sorted(V v) {
  if (v[0] < v[1])
    swap(v[0], v[1]);
  if (v[1] < v[2])
    swap(v[1], v[2]);
  if (v[0] < v[1])
    swap(v[0], v[1]);
  if (v[3] < v[4])
    swap(v[3], v[4]);
  return v;
}

Z terminal(V v) {
  int n = total(v);
  if (n % 2)
    return 0;
  if (!n)
    return 1;
  v = sorted(v);
  assert(v[0] < 28 && v[1] < 27 && v[2] < 26 && v[3] < 21 && v[4] < 17);
  auto &entry = memo[v[0]][v[1]][v[2]][v[3]][v[4]];
  if (entry)
    return entry - 1;
  Z result = 0;
  for (int l = 1; l <= n / 2; l++)
    for (int u = 0; u <= min(1, v[3] / l); u++)
      for (int w = 0; w <= min(1, v[4] / l); w++) {
        int sign = (l % 2 == 0 && u + w == 1) ? -1 : 1;
        for (int i = 0; i <= v[0] / l; i++)
          for (int j = 0; j <= v[1] / l; j++)
            for (int k = (i + j + u + w) % 2; k <= v[2] / l; k += 2) {
              int degree = i + j + k + u + w;
              if (!degree)
                continue;
              result += degree * sign *
                        terminal({v[0] - l * i, v[1] - l * j, v[2] - l * k,
                                  v[3] - l * u, v[4] - l * w});
            }
      }
  assert(result >= 0 && result % n == 0 && (result / n) < (Z(1) << 88));
  ++assigned;
  entry = result / n + 1;
  return entry - 1;
}

// Fill the hook with one box below the corner, in the order of the five labels.
int one(V v) {
  int head = 0;
  while (!v[head])
    head++;
  int m = 0;
  for (int i = head + (head < 3); i < 5; i++) {
    if (!v[i])
      continue;
    --v[i];
    if (v[head] && v[3] <= 1 && v[4] <= 1)
      ++m;
    ++v[i];
  }
  return m;
}

Z first(V w) {
  if (total(w) % 2 == 0)
    return 0;
  Z ans = 0;
  for (int u = 0; u <= min(2, w[3]); u++)
    for (int v = 0; v <= min(2, w[4]); v++)
      for (int i = 0; i <= w[0]; i++)
        for (int j = 0; j <= w[1]; j++)
          for (int k = 1 - (i + j + u + v) % 2; k <= w[2]; k += 2) {
            if (i + j + k + u + v < 3)
              continue;
            int m = one({i, j, k, u, v});
            if (m)
              ans += m * terminal({w[0] - i, w[1] - j, w[2] - k, w[3] - u,
                                   w[4] - v});
          }
  assert(ans < (Z(1) << 105));
  return ans;
}

int64_t weight(int x, int y, int z, int u, int v, int excess) {
  Z out = 0;
  for (int i = 0; i <= 1; i++)
    for (int j = 0; j <= 1; j++)
      for (int k = 0; k <= 1; k++)
        for (int b = 0; b <= 1; b++) {
          V w{x + i + j, y - i + k, z - j - k, u + b, v - b};
          if (*min_element(w.begin(), w.end()) < 0)
            continue;
          out += (1 - 2 * ((i + j + k + b) % 2)) *
                 (excess ? first(w) : terminal(w));
        }
  assert(out >= 0 && out <= INT64_MAX);
  return int64_t(out);
}

int main() {
  int p, k, groups = 0;
  int64_t m, h, d, t, f;
  while (cin >> p >> k >> m >> h >> d >> t >> f) {
    int x = p - (k == 3), y = p - (k >= 2), z = p - 1;
    assert(weight(x, y, z, k, 0, 1) == m);
    assert(weight(p, p, p, 0, 0, 1) == h);
    assert(weight(p, p, p - 1, 0, 0, 0) == d);
    assert(weight(x, y, z, k - 1, 0, 0) == t);
    assert(weight(x - (k == 2), y - (k == 1), z - (k == 3), k, 0, 0) == f);
    if (p == 13 || p == 15 || p == 17) {
      ++groups;
      for (int s = 0; s <= p - 1; s++) {
        int64_t stable = weight(x - s, y - s, z - s, k + s, s, 1);
        assert(s % 2 == 0 || stable == 0);
        cout << p << " " << k << " " << s << " " << stable << endl;
      }
    }
  }
  cerr << "cached terminal weights " << assigned << endl;
  assert(groups == 9);
}
