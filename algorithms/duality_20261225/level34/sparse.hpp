#include "field.hpp"
#include <cstring>
// Small support in the recoupling blocks. The sample only selects the
// multiplication algorithm. Every entry of both factors is used in the result.
template <class F> inline void each(const byte1 *a, int n, F fn) {
  int x = 0;
  for (; x + 8 <= n; x += 8) {
    uint64_t mask;
    std::memcpy(&mask, a + x, 8);
    if (!mask)
      continue;
    for (int r = 0; r < 8; r++)
      if (a[x + r])
        fn(x + r, int(a[x + r]));
  }
  for (; x < n; x++)
    if (a[x])
      fn(x, int(a[x]));
}
inline int estimate(View a) {
  int count = 0;
  unsigned int x = 17;
  for (int j = 0; j < 80; j++) {
    x = 1664525 * x + 1013904223;
    unsigned i = (uint64_t(x) * a.m) >> 32;
    x = 1664525 * x + 1013904223;
    unsigned k = (uint64_t(x) * a.n) >> 32;
    count += a[i][k] != 0;
  }
  return count;
}
bool sparse_add(View c, View a, View b, int factor) {
  if (a.n > 65000 || b.n > 65000 || Int(b.n) * b.m > 70000000)
    return false;
  int sb = estimate(b);
  if (sb >= 18 || (sb + 1) * (estimate(a) + 1) > 38)
    return false;
  struct Item {
    uint16_t col;
    byte1 val;
  };
  static vector<Item> terms;
  static Vec ix, hits, work, marked;
  int m = a.m, n = b.n, k = a.n;
  ix.resize(k + 1);
  terms.clear();
  for (int r = 0; r < k; r++) {
    ix[r] = terms.size();
    each(b[r], n,
         [&](int j, int x) { terms.push_back({uint16_t(j), byte1(x)}); });
    if (terms.size() > 2000000)
      return false;
  }
  ix[k] = terms.size();
  if (!ix[k])
    return true;
  work.assign(n, 0);
  marked.assign(n, -1);
  for (int i = 0; i < m; i++) {
    hits.clear();
    each(a[i], k, [&](int r, int x) {
      for (int h = ix[r]; h < ix[r + 1]; h++) {
        int j = terms[h].col;
        if (marked[j] != i) {
          marked[j] = i;
          hits.push_back(j);
          work[j] = 0;
        }
        work[j] += x * terms[h].val;
      }
    });
    for (int j : hits)
      c[i][j] = centre(c[i][j] + factor * mod(work[j]));
  }
  return true;
}
