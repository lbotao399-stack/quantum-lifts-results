// Exact trace-log coefficients in the original H,E,F basis.
// One input word of length n has content (h,h,h) plus its symmetric moments.
// No floating point values, no external trace identities, no finite-field
// arithmetic. Usage: ./axial_moments [top|low] [audit]. See NINTH.md.
#ifdef NDEBUG
#error "Assertions are part of this certificate"
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <ctime>
#include <iostream>
#include <map>
#include <numeric>
#include <string>
#include <vector>
using namespace std;
bool audit = false;
using L = long long;
using I = __int128_t;
using V = array<int, 3>;
using W = array<int, 30>;
struct T {
  L k = 0, w = 0;
};
struct P {
  I k = 0, w = 0;
};
using Row = array<I, 2>;
L checked(I v) {
  assert(v >= -((I)1 << 62) && v < ((I)1 << 62));
  return (L)v;
}
I gcd128(I a, I b) {
  if (a < 0)
    a = -a;
  if (b < 0)
    b = -b;
  while (b) {
    I t = a % b;
    a = b;
    b = t;
  }
  return a;
}
string show(I x) {
  if (x < 0)
    return "-" + show(-x);
  if (x < 10)
    return string(1, char('0' + x));
  return show(x / 10) + char('0' + x % 10);
}
string rat(I a, I b) {
  I d = gcd128(a, b);
  return show(a / d) + (d == b ? "" : "/" + show(b / d));
}
L multin[25][25][25], p3[25];
int height(V a) { return a[0] + a[1] + a[2]; }
L content_size(V a) { return multin[a[0]][a[1]][a[2]]; }
V operator+(V x, V y) { return {x[0] + y[0], x[1] + y[1], x[2] + y[2]}; }
int idx(const V &x) { return x[0] * 625 + x[1] * 25 + x[2]; }
V unit(int a) {
  V v{};
  v[a] = 1;
  return v;
}
V edge[64] = {{2, 0, 0}, {1, 1, 0}, {1, 0, 1}, {0, 2, 0}, {0, 1, 1}, {0, 0, 2}};
struct Rank {
  vector<int> quick[16];
  Rank() {
    p3[0] = 1;
    for (int i = 1; i <= 24; i++)
      p3[i] = 3 * p3[i - 1];
    multin[0][0][0] = 1;
    for (int n = 1; n <= 24; n++)
      for (int a = 0; a <= n; a++)
        for (int b = 0; b <= n - a; b++) {
          int c = n - a - b;
          multin[a][b][c] = (a ? multin[a - 1][b][c] : 0) +
                            (b ? multin[a][b - 1][c] : 0) +
                            (c ? multin[a][b][c - 1] : 0);
        }
    quick[0] = {0};
    for (int n = 1; n <= 15; n++) {
      quick[n].resize(p3[n]);
      vector<int> top(15625);
      for (int i = 0; i < p3[n]; i++) {
        V c{};
        int k = i;
        for (int j = 0; j < n; j++) {
          c[k % 3]++;
          k /= 3;
        }
        quick[n][i] = top[idx(c)]++;
      }
    }
  }
  // Rank among words with the same content
  int operator()(int n, L x) const {
    if (n <= 15)
      return quick[n][x];
    V c{};
    L r = 0;
    for (int l = 0; l < n; l++) {
      int a = x % 3;
      x /= 3;
      c[a]++;
      if (a && c[0])
        r += multin[c[0] - 1][c[1]][c[2]];
      if (a == 2 && c[1])
        r += multin[c[0]][c[1] - 1][c[2]];
    }
    assert(r < 2147483647);
    return int(r);
  }
} ranking;
struct Tab;
struct Split {
  Tab *a, *b;
  L scale;
};
struct Tab {
  int h, deg, n;
  string mon;
  V count;
  bool Wok = false;
  L den = 1;
  vector<T> val;
  map<int, vector<Split>> splits; // left content index
  Tab *prev = nullptr;
  L revscale = 0;
  T get(L x) const { return val.at(ranking(n, x)); }
  // First two positions are x,y. Rotate the other positions to keep the native
  // cut order.
  P delta(int x, int y, const int *v) const {
    P res{};
    if (x == y)
      return res;
    int z = 3 - x - y;
    L p = 0, r = 0, suf[31] = {}, c = 0;
    for (int k = n - 3; k >= 0; k--)
      suf[k] = suf[k + 1] + v[k] * p3[n - 3 - k];
    for (int k = 0; k < n - 2; k++) {
      if (v[k] == z) {
        if (auto it = splits.find(c); it != splits.end())
          for (const auto &t : it->second) {
            auto a = t.a->get(p), b = t.b->get(suf[k + 1]);
            res.k += (I)t.scale * a.k * b.k;
            if (Wok)
              res.w += t.scale * ((I)a.k * b.w + (I)a.w * b.k);
          }
        if (Wok) {
          auto u = prev->get(r * p3[n - 3 - k] + suf[k + 1]);
          res.w += (I)(k & 1 ? 4 : -4) * revscale * u.k;
        }
      }
      p = 3 * p + v[k];
      r += p3[k] * v[k];
      c += v[k] == 0 ? 625 : v[k] == 1 ? 25 : 1;
    }
    if ((y - x + 3) % 3 == 2) {
      res.k = -res.k;
      res.w = -res.w;
    }
    return res;
  }
  T high(const W &w) const { // pure order 7 by a shear
    int j = audit ? n - 1 : 0;
    while (w[j] != (audit ? 1 : 0))
      j += audit ? -1 : 1;
    P u{};
    for (int a = 0; a < n; a++)
      if (w[a] == (audit ? 2 : 1)) {
        W t = w;
        auto move = [&](int k) {
          if (t[k] == t[k + 1])
            return;
          W rest;
          for (int l = 0; l < n - 2; l++)
            rest[l] = t[(k + l + 2) % n];
          P d = delta(t[k], t[k + 1], rest.data());
          u.k += d.k;
          u.w += d.w;
          swap(t[k], t[k + 1]);
        };
        int q = min(a, j), b = max(a, j);
        for (int i = q; i < b; i++)
          move(i);
        for (int i = b - 2; i >= q; i--)
          move(i);
      }
    return T{checked(u.k), checked(u.w)};
  }
  // Sorting fixes differences. The prescribed symmetric mean fixes the common
  // constant.
  void fill() {
    L len = content_size(count);
    if (h == 7) {
      den = checked((I)den * (h + 1));
      return;
    }
    val.resize(len);
    if (h == 0) {
      L k = deg <= 1 ? 1 : 0;
      for (auto &v : val)
        v.k = k;
      return;
    }
    W w{};
    int k = 0;
    for (int i = 0; i < 3; i++)
      for (int j = 0; j < count[i]; j++)
        w[k++] = i;
    L i = 0;
    P tot{};
    do {
      for (int j = audit ? n - 2 : 0; j >= 0 && j < n - 1; j += audit ? -1 : 1)
        if (w[j] > w[j + 1]) {
          int x = w[j], y = w[j + 1];
          W rest{};
          L r = 0;
          for (int l = 0; l < n; l++) {
            r = 3 * r + (l == j ? y : l == j + 1 ? x : w[l]);
            if (l < n - 2)
              rest[l] = w[(j + l + 2) % n];
          }
          int previndex = ranking(n, r);
          assert(previndex < i);
          T base = val[previndex];
          P d = delta(x, y, rest.data());
          val[i] = {checked(d.k + base.k), checked(d.w + base.w)};
          break;
        }
      tot.k += val[i].k;
      tot.w += val[i].w;
      i++;
    } while (next_permutation(w.begin(), w.begin() + n));
    assert(i == len);
    I g = gcd128(gcd128(tot.k, len), tot.w);
    len /= g;
    tot.k /= g;
    tot.w /= g;
    den = checked((I)den * len);
    L div = den;
    for (auto &v : val) {
      v = {checked((I)v.k * len - tot.k), checked((I)v.w * len - tot.w)};
      if (div > 1)
        div = gcd(gcd(div, v.k), v.w);
    }
    if (div > 1) {
      for (auto &v : val)
        v.k /= div, v.w /= div;
      den /= div;
    }
  }
};
map<pair<int, string>, Tab> tables;
Tab &make(int h, string mon) {
  auto key = make_pair(h, mon);
  if (tables.count(key))
    return tables.at(key);
  auto &t = tables[key];
  t.mon = mon;
  t.h = h;
  t.deg = mon.size();
  // Only the unmarked colour trace can have the orthogonal reversal term.
  t.Wok = h <= 3 || t.deg == 0;
  // The orthogonal twist is evaluated on the even K symbol alone.
  // Single-gaugino variation differentiates only the splitting rule.
  for (char a : mon)
    if (height(edge[a - 48]) % 2)
      t.Wok = false;
  t.count = {h, h, h};
  for (char a : mon)
    t.count = t.count + edge[a - 48];
  t.n = height(t.count);
  auto setden = [&](L d) { t.den = checked((I)t.den / gcd(t.den, d) * d); };
  if (h) {
    if (t.Wok) {
      t.prev = &make(h - 1, mon);
      setden(t.prev->den);
    }
    int k = t.deg;
    for (int j = 0; j < h; j++)
      for (int mask = 0; mask < (1 << k); mask++) {
        string x, y;
        bool first = true;
        for (int b = 0; b < k; b++) {
          if (b && mon[b] == mon[b - 1] && (mask >> b & 1) &&
              !(mask >> (b - 1) & 1))
            first = false;
          if (mask >> b & 1)
            x += mon[b];
          else
            y += mon[b];
        }
        if (!first || int(x.size()) > j + 1 || int(y.size()) > h - j)
          continue;
        Tab &a = make(j, x), &b = make(h - 1 - j, y);
        L d = checked((I)a.den * b.den);
        setden(d);
        t.splits[idx(a.count)].push_back(Split{&a, &b, d});
      }
    if (t.Wok)
      t.revscale = t.den / t.prev->den;
    for (auto &v : t.splits)
      for (auto &u : v.second)
        u.scale = t.den / u.scale;
  }
  t.fill();

  return t;
}
struct Aux {
  int sgn = 0, trip = 0, pairs = 0, pairs2 = 0;
  // Twice auxiliary trace, counts of triples, signed H pair, signed ordered
  // disjoint double H pair
  Aux(const W &v, int n) {
    if (!n) {
      sgn = 2;
      return;
    }
    if (audit && n <= 12) {
      // Contract the literal matrices after collapsing each allowed pair.
      // A cyclic HH block is replaced by H. Three H factors already multiply to
      // H.
      auto eval = [&](int a, int b) {
        int value = 0;
        for (int j = 0; j < 2; j++) {
          int i = j, x = 1;
          for (int k = 0; k < n; k++) {
            if (k == a || k == b)
              continue;
            if (v[k] == 0)
              x *= 1 - 2 * i;
            else if (i == v[k] - 1)
              i = 1 - i;
            else {
              x = 0;
              break;
            }
          }
          if (i == j)
            value += x;
        }
        return value;
      };
      sgn = eval(-1, -1);
      for (int i = 0; i < n; i++)
        if (n >= 2 && !v[i] && !v[(i + 1) % n]) {
          pairs += eval(i, -1);
          if (n >= 3 && !v[(i + 2) % n])
            trip += sgn;
          for (int j = 0; j < n; j++)
            if (!v[j] && !v[(j + 1) % n] && i != j && (i + 1) % n != j &&
                (j + 1) % n != i)
              pairs2 += eval(i, j);
        }
      return;
    }
    for (int start = 0; start < 2; start++) {
      int row = start, c = 1, b = 0, k = 0, t = 0;
      for (int i = 0; i < n; i++) {
        if (v[i]) {
          if (row != v[i] - 1) {
            c = 0;
            break;
          }
          row ^= 1;
        } else {
          int a = 1 - 2 * row;
          c *= a;
          if (n >= 2 && !v[(i + 1) % n]) {
            b += a;
            k++;
            if (n >= 3 && !v[(i + 2) % n])
              t++;
          }
        }
      }
      if (c && row == start) {
        sgn += c;
        trip += c * t;
        pairs += b * c;
        if (n >= 4)
          pairs2 += c * (b * b - k - 2 * t);
      }
    }
  }
};
template <class F> void alternating(V v, int first, F fun) {
  if (v[1] != v[2])
    return;
  int n = height(v);
  W w{};
  int pos = 0;
  for (int i = 0; i < v[0]; i++)
    w[pos++] = 0;
  for (int i = 0; i < 2 * v[1]; i++)
    w[pos++] = 1;
  do {
    if (first >= 0 && w[0] != (first > 0))
      continue;
    for (int start = 1; start <= (v[1] ? 2 : 1); start++) {
      W u = w;
      int b = start;
      for (int i = 0; i < n; i++)
        if (w[i])
          u[i] = b, b = 3 - b;
      if (first >= 0 && u[0] != first)
        continue;
      fun(u, Aux(u, n));
    }
  } while (next_permutation(w.begin(), w.begin() + n));
}
struct Output {
  map<string, Row> cols;
  void add(string s, I v, T t) {
    auto &r = cols[s];
    r[0] += v * t.k;
    r[1] += v * t.w;
  }
  void print(Tab &t) {
    for (auto [k, g] : cols) {
      if (g == Row{})
        continue;
      I den = 2 * (I)t.den;
      if (k == "L" || k == "D" || k == "44" || k == "a")
        den *= t.n;
      cout << t.h << " ";
      if (t.mon.empty())
        cout << "-";
      for (char c : t.mon) {
        auto x = edge[c - 48];
        cout << x[0] << x[1] << x[2];
      }
      cout << " " << k;
      for (I v : g)
        cout << " " << rat(v, den);
      cout << "\n";
    }
    cout.flush();
  }
};
void emit(Tab &t) {
  int h = t.h, n = t.n;
  int sign = n % 2 ? -1 : 1;
  Output out;
  bool deform = h <= 6;
  auto get = [&](const W &w) {
    if (h == 7)
      return t.high(w);
    L code = 0;
    for (int i = 0; i < n; i++)
      code = 3 * code + w[i];
    return t.get(code);
  };
  alternating(t.count, -1, [&](const W &w, Aux A) {
    if (!n)
      return;
    T v = get(w);
    out.add("L", -sign * A.sgn, v);
    out.add("D", -sign * A.trip, v);
    out.add("44", sign * A.pairs2, v);
    out.add("a", sign * A.pairs, v);
    if (h == 7) {
      // At this order the pure three-by-three marker form is isotropic.
      int ch = 0, ca = 0;
      for (int j = 0; j <= n; j++) {
        W q{};
        for (int k = 0; k < n; k++)
          q[k + (k >= j)] = w[k];
        if (j == 0)
          ca = Aux(q, n + 1).pairs;
        W z{};
        copy_n(q.begin(), n + 1, z.begin() + 1);
        ch += Aux(z, n + 2).sgn;
      }
      out.add("03", sign * ca, v);
      out.add("00", sign * ch, v);
    }
  });
  if (h < 7) {
    for (int i = 0; i < 3; i++) {
      alternating(t.count + unit(i), i, [&](const W &u, Aux A) {
        W w{};
        copy_n(u.begin() + 1, n, w.begin());
        auto x = get(w);
        out.add(to_string(i) + "3", sign * A.pairs, x);
        out.add("a" + to_string(i), sign * A.sgn, x);
        out.add("b" + to_string(i), sign * A.trip, x);
      });
      for (int j = i; j < 3; j++) {
        string k = to_string(i) + to_string(j);
        alternating(t.count + unit(i) + unit(j), i, [&](const W &u, Aux A) {
          if (!A.sgn && !A.trip)
            return;
          for (int l = 1; l < n + 2; l++)
            if (u[l] == j) {
              W w{};
              int a = 0;
              for (int b = 1; b < n + 2; b++)
                if (b != l)
                  w[a++] = u[b];
              auto v = get(w);
              out.add(k, sign * A.sgn, v);
              if (deform)
                out.add("D" + k, sign * A.trip, v);
            }
        });
      }
    }
  }
  out.print(t);
}
int main(int argc, char **argv) {
  int top = 6;
  for (int n : {3, 4, 6})
    for (int i = 0; i <= n; i++)
      for (int j = 0; j <= n - i; j++)
        edge[top++] = {i, j, n - i - j};
  // Two ranges. Higher orders use only elementary bilinears, and single
  // scalar quartics. Short orders carry arbitrary symmetric test tensors.
  assert(argc == 2 || argc == 3);
  assert(string(argv[1]) == "top" || string(argv[1]) == "low");
  bool full = string(argv[1]) == "low";
  audit = argc > 2;
  if (audit)
    assert(string(argv[2]) == "audit");
  int last = full ? 2 : 7;
  for (int h = 0; h <= last; h++) {
    vector<vector<int>> patterns = {{}};
    if (full) {
      patterns.insert(patterns.end(), {{2},
                                       {3},
                                       {4},
                                       {6},
                                       {2, 2},
                                       {2, 3},
                                       {2, 4},
                                       {3, 3},
                                       {2, 2, 2},
                                       {2, 2, 3}});

    } else if (h <= 5) {
      patterns.push_back({2});
      if (h <= 3)
        patterns.insert(patterns.end(), {{2, 2}, {2, 2, 2}, {4}});
    }
    for (auto at : patterns) {
      if (int(at.size()) > h + 1)
        continue;
      auto recur = [&](auto &self, string q) -> void {
        if (q.size() < at.size()) {
          int l =
              q.size() && at[q.size() - 1] == at[q.size()] ? q.back() - 48 : 0;
          for (int i = l; i < top; i++)
            if (height(edge[i]) == at[q.size()])
              self(self, q + char(48 + i));
          return;
        }
        V c{h, h, h};
        for (char u : q)
          c = c + edge[u - 48];
        if (abs(c[1] - c[2]) > 2)
          return;
        if (!full && (h > 4 || at.size() == 3 || at == vector<int>{4}) &&
            c[1] != c[2])
          return;
        auto &t = make(h, q);
        emit(t);
        if (h == last || (!full && ((h == 3 && at.size() == 3) ||
                                    (h == 5 && at.size() == 1))))
          vector<T>().swap(t.val);
      };
      recur(recur, "");
    }
  }
}
