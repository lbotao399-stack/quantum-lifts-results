// Independent native SU(3) calculation. No Taylor paths and no colour
// intertwiners.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <fstream>
#include <map>
#include <numeric>
#include <string>
#include <unordered_map>
#include <vector>
using namespace std;

using Perm = array<int, 10>;
using Key = uint64_t;
using Integer = int64_t;
using Large = __int128;
const Perm unit{0, 1, 2, 3, 4, 5, 6, 7, 8, 9};
Key rename(const Perm &x, const Perm &g) {
  Key u = 0;
  for (int i : unit)
    u |= Key(g[x[i]]) << (4 * g[i]);
  return u;
}
Perm unpack(Key x) {
  Perm a;
  for (int i : unit)
    a[i] = (x >> (4 * i)) & 15;
  return a;
}
Perm cycles(string lengths) {
  Perm a;
  int n = 0;
  for (char c : lengths) {
    int d = c - '0';
    assert(n + d <= 10 && d > 1);
    for (int i = 0; i < d; i++)
      a[n + i] = n + (i + 1) % d;
    n += d;
  }
  assert(n == 10);
  return a;
}
Integer power[21];
struct Term {
  int weight;
  string types;
  Perm positions;
  Perm flavours;
};
vector<Term> read() {
  ifstream file("native");
  vector<Term> T;
  string word, lengths;
  int c;
  while (file >> c >> word >> lengths) {
    // Sort whole traces by length and include every fermionic sign.
    vector<pair<int, int>> pieces;
    int j = 0;
    for (auto q : lengths) {
      pieces.emplace_back(q - '0', j);
      j += q - '0';
    }
    assert(j == 10 && word.size() == 10);
    sort(pieces.begin(), pieces.end());
    Perm p;
    j = 0;
    for (auto [n, off] : pieces)
      for (int k = 0; k < n; k++)
        p[j++] = off + k;
    stable_sort(p.begin(), p.end(),
                [&](int i, int k) { return word[i] < word[k]; });
    for (int i : unit)
      for (int k = 0; k < i; k++)
        if (word[p[k]] >= '3' && p[k] > p[i])
          c = -c;
    Perm f;
    for (int i : unit)
      f[i] = word[p[i]] - '0';
    for (auto &x : p) {
      int k = 0;
      for (auto [n, off] : pieces) {
        if (off <= x && x < off + n) {
          x = k + x - off;
          break;
        }
        k += n;
      }
    }
    sort(lengths.begin(), lengths.end());
    T.push_back({c, lengths, p, f});
  }
  assert(T.size() == 6139);
  return T;
}
using Sum = unordered_map<Key, Integer>;
// Right trace permutation in slots ordered by flavour. Sum all occurrences of
// each species.
void right(Sum &v, const Term &a, Perm &p, int i, int s) {
  if (i == 10) {
    Perm g;
    for (int j : unit)
      g[p[j]] = j;
    v[rename(cycles(a.types), g)] += s * a.weight;
    return;
  }
  for (int k = i; k < 10 && a.flavours[k] == a.flavours[i]; k++) {
    swap(p[i], p[k]);
    right(v, a, p, i + 1, k == i || a.flavours[i] < 3 ? s : -s);
    swap(p[i], p[k]);
  }
}
struct Reducer {
  vector<Perm> reduced;
  vector<int> loops;
  explicit Reducer(const Perm &v) : reduced(1024), loops(1024) {
    reduced[0] = v;
    for (int m = 1; m < 1024; m++) {
      int i = __builtin_ctz(m), u = m & (m - 1);
      auto &a = reduced[m];
      a = reduced[u];
      loops[m] = loops[u];
      if (a[i] == i) {
        loops[m]++;
        continue;
      }
      int j = i;
      while (a[j] != i)
        j = a[j];
      a[j] = a[i];
      a[i] = i;
    }
  }
};
Integer colour(const Reducer &L, Perm b) {
  // b is the holomorphic right trace. Reverse in the radial two-point function.
  Perm r;
  for (int i : unit)
    r[b[i]] = i;
  Reducer R(r);
  Integer z = 0;
  for (int m = 0; m < 1024; m++) {
    int n = 10 - __builtin_popcount(m);
    int k = n + L.loops[m] + R.loops[m];
    unsigned live = 1023 ^ m;
    while (live) {
      int i = __builtin_ctz(live);
      ++k;
      do {
        live ^= 1u << i;
        i = R.reduced[m][L.reduced[m][i]];
      } while (live & (1u << i));
    }
    assert(k <= 20);
    z += (n % 2 ? -1 : 1) * power[k];
  }
  return z;
}
string decimal_text(Large x) {
  if (x < 0)
    return "-" + decimal_text(-x);
  return (x >= 10 ? decimal_text(x / 10) : "") + to_string(int(x % 10));
}
int main() {
  power[0] = 1;
  for (int i = 1; i <= 20; i++)
    power[i] = 3 * power[i - 1];
  auto T = read();
  Large value = 0;
  Integer cases = 0;
  map<Perm, vector<Term>> groups;
  for (auto &a : T)
    groups[a.flavours].push_back(a);
  map<string, Sum> full;
  for (auto &[f, rows] : groups) {
    Sum R;
    for (auto &a : rows) {
      Perm p = a.positions;
      right(R, a, p, 0, 1);
    }
    Integer n = 1;
    for (int i = 0; i < 10; i++)
      n *= 1 + count(f.begin(), f.begin() + i, f[i]);
    cases += n * rows.size() * rows.size();
    for (auto [b, c] : R)
      if (c) {
        Perm u = unpack(b);
        for (auto &a : rows)
          full[a.types][rename(u, a.positions)] += a.weight * c;
      }
    cout << "terms " << rows.size() << " relabelled " << R.size() << endl;
  }
  assert(cases == 268924032);
  for (auto &[k, w] : full) {
    Perm x = cycles(k);
    Key y = rename(x, unit);
    vector<Perm> auto_left;
    Perm g = unit;
    do {
      if (rename(x, g) == y)
        auto_left.push_back(g);
    } while (next_permutation(g.begin(), g.end()));
    Reducer L(x);
    int sums = 0;
    Large part = 0;
    for (auto &[b, c] : w)
      if (c) {
        auto u = unpack(b);
        Integer z = 0;
        for (auto &p : auto_left) {
          auto it = w.find(rename(u, p));
          if (it != w.end()) {
            z += it->second;
            it->second = 0;
          }
        }
        if (z) {
          sums++;
          part += Large(colour(L, u)) * z;
        }
      }
    cout << "left " << k << " colours " << sums << " numerator "
         << decimal_text(part) << endl;
    value += part;
  }
  Integer denom = 630 * 630 * power[10];
  Integer d = gcd(Integer(value % denom), denom);
  assert(value == Large(2404682560L) * denom);
  cout << "native Wick contractions " << cases << " norm "
       << decimal_text(value / d) << "/" << denom / d << endl;
}
