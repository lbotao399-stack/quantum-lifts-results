// Ordered trace-log moments by symmetric prefixes. See PREFIX.md.
// Each requested multiset has an independent exact rational evaluation.
// The input gives the largest cut order, the largest order needing the
// orthogonal correction, the largest number of shifts, and the labels.
#ifdef NDEBUG
#error "Assertions must be enabled"
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <string>
#include <tuple>
#include <unordered_map>
#include <vector>

using namespace std;
using I = __int128_t;
using Code = uint64_t;
I gcd128(I a, I b) {
  if (a < 0)
    a = -a;
  if (b < 0)
    b = -b;
  while (b) {
    auto q = a % b;
    a = b;
    b = q;
  }
  return a;
}
I lcm128(I a, I b) { return a / gcd128(a, b) * b; }
string decimal(I a) {
  if (a < 0)
    return "-" + decimal(-a);
  if (a < 10)
    return string(1, char(48 + a));
  return decimal(a / 10) + char(48 + a % 10);
}
string frac(I a, I b) {
  auto k = gcd128(a, b);
  return decimal(a / k) + (k == b ? "" : "/" + decimal(b / k));
}
// S and V select one axial cubic and quintic, Q the auxiliary
// quadratic and FOUR the auxiliary quartic direction. DQ and DQQ
// include one derivative in S. Store ordinary power coefficients.
enum Mark { PLAIN, S, SS, V, Q, QQ, FOUR, QFOUR, DQ, DQQ, NUM_MARKS };
int combine(int a, int b) {
  if (!a || !b)
    return a + b;
  if (a == S && b == S)
    return SS;
  if (a == Q && b == Q)
    return QQ;
  if ((a == Q && b == FOUR) || (b == Q && a == FOUR))
    return QFOUR;
  if ((a == Q && b == S) || (b == Q && a == S))
    return DQ;
  if ((a == QQ && b == S) || (b == QQ && a == S) || (a == Q && b == DQ) ||
      (b == Q && a == DQ))
    return DQQ;
  return -1;
}
// States 2*r+i carry i in the defining two-dimensional auxiliary
// representation and r further H letters still due on the path.
constexpr int N = 10;
struct Edge {
  int state, mark, coeff;
};
vector<Edge> next_edge[3][N], prev_edge[3][N];
void edges() {
  auto put = [](int k, int i, int j, int f, int x) {
    next_edge[k][i].push_back({j, f, x});
    prev_edge[k][j].push_back({i, f, x});
  };
  for (int i = 0; i < 2; i++) {
    int z = i == 0 ? -1 : 1;
    put(0, i, i, PLAIN, z);
    put(0, i, i + 2, Q, z);
    put(0, i, i + 4, S, z);
    put(0, i, i + 8, V, z);
    put(0, i, i + 6, FOUR, z);
    for (int r = 1; r <= 4; r++)
      put(0, i + 2 * r, i + 2 * r - 2, PLAIN, 1);
  }
  put(1, 0, 1, PLAIN, -1);
  put(2, 1, 0, PLAIN, -1);
}
// Three five-bit fields per prefix, with the second prefix starting at bit 15.
constexpr int basis[] = {1, 32, 1024};
int num(int t, int i) { return (t >> (5 * i)) & 31; }
struct Entry {
  I coeff;
  int t, a, b, f;
};
struct Block {
  I den = 1;
  vector<Entry> e;
  array<vector<Entry>, N> by_row;
  vector<Entry> ak[3][N];
  void prepare() {
    for (auto x : e) {
      by_row[x.a].push_back(x);
      for (int i = 0; i < 3; i++)
        for (auto cut : prev_edge[i][x.a]) {
          int f = combine(x.f, cut.mark);
          if (f >= 0)
            ak[i][cut.state].push_back(
                {x.coeff * cut.coeff, x.t, cut.state, x.b, f});
        }
    }
  }
};
struct Acc {
  unordered_map<Code, I> terms;
  void add(int t, int a, int b, int f, I v) {
    assert(t >= 0 && t < (1 << 30) && a >= 0 && b >= 0 && a < 100 && b < 100);
    if (v && f >= 0)
      terms[(((Code(t) << 8) | a) << 12) | (b << 4) | f] += v;
  }
  void finish(Block &g, I den, bool prepare = false) {
    I d = den;
    for (auto &it : terms)
      if (it.second)
        d = gcd128(d, it.second);
    g.den = den / d;
    g.e.reserve(terms.size());
    for (auto [z, c] : terms)
      if (c) {
        assert(c % d == 0);
        g.e.push_back({c / d, int(z >> 20), int(z >> 12) & 255,
                       int(z >> 4) & 255, int(z & 15)});
      }
    if (prepare)
      g.prepare();
  }
};
using Series = vector<Block>;
struct Key {
  int h;
  string mon;
};
// The same symmetric moment may occur repeatedly. Count each split of
// its multiplicity once.
vector<pair<Key, Key>> splits(int h, const string &mon) {
  vector<pair<Key, Key>> d;
  for (int j = 0; j < h; j++)
    for (int mask = 0; mask < (1 << mon.size()); mask++) {
      string x, y;
      bool first = true;
      for (int i = 0; i < int(mon.size()); i++) {
        if (i && mon[i] == mon[i - 1] && (mask >> i & 1) &&
            !(mask >> (i - 1) & 1))
          first = false;
        ((mask >> i & 1) ? x : y) += mon[i];
      }
      auto good = [](int h, const string &z) {
        return count_if(z.begin(), z.end(), [](char c) { return c >= 3; }) <=
               1 + h;
      };
      if (first && good(j, x) && good(h - 1 - j, y))
        d.push_back({{j, x}, {h - 1 - j, y}});
    }
  return d;
}
struct Term {
  int p, r;
  const Block *a, *b;
};
// K: one prefix. DUO: two adjacent prefixes. Y: a prefix on each
// side of the reversed segment. W: orthogonal trace correction alone.
enum Mode { K, Y, W, DUO };
map<tuple<int, string, int>, Series> data_s[4];
// Symbols 0,1,2 are constant displacements. Later symbols are
// independent symmetric moments, never displacements.
vector<string> symbols = {"100", "010", "001"};
int degree(const string &m) {
  int n = 0;
  for (char i : m)
    for (char c : symbols.at(i))
      n += c - 48;
  return n;
}
I factorial(int x) { return x ? x * factorial(x - 1) : 1; }
pair<int, I> mean(const string &l) {
  int t = 0, num = 0;
  I div = 1;
  for (int i = 0; i < 3; i++)
    div *= factorial(count(l.begin(), l.end(), i));
  for (char i : l) {
    for (int j = 0; j < 3; j++) {
      int p = symbols[i][j] - 48;
      t += basis[j] * p;
      if (i >= 3)
        div *= factorial(p);
    }
    if (i >= 3)
      num++;
  }
  return {t, num >= 2 ? 0 : factorial(degree(l)) / div};
}
const array<array<int, 4>, 6> eps = {{{0, 1, 2, 1},
                                      {0, 2, 1, -1},
                                      {1, 2, 0, 1},
                                      {1, 0, 2, -1},
                                      {2, 0, 1, 1},
                                      {2, 1, 0, -1}}};

Series &solve(int h, string l, Mode mode, int middle = 0) {
  if (mode == DUO && !middle)
    return solve(h, l, K);
  auto &box = data_s[mode];
  auto &out = box[{h, l, middle}];
  if (!out.empty())
    return out;
  int lim = degree(l) + h;
  assert(lim < 31);
  out.resize(lim + 2);
  auto spl = splits(h, l);
  for (int m = lim; m >= 0; m--) {
    // A prefix derivative comes from the next longer prefix. For
    // two adjacent prefixes it also removes one middle letter.
    auto &top = mode == DUO ? solve(h, l, DUO, middle - 1)[m + 1] : out[m + 1];
    I den = top.den;
    vector<Term> prods, inner;
    auto append = [&](int p, int r, const Series &x, const Series &y) {
      if (p >= int(x.size() - 1) || r >= int(y.size() - 1))
        return;
      if (x[p].e.empty() || y[r].e.empty())
        return;
      prods.push_back({p, r, &x[p], &y[r]});
      den = lcm128(den, x[p].den * y[r].den);
    };
    const Block *R = nullptr;
    vector<const Block *> twist;
    if (mode == Y) {
      R = &solve(h, l, DUO, middle)[m];
      den = lcm128(den, R->den);
    }
    if (mode == W && m && h) {
      for (int q = 0; q < m; q++) {
        R = &solve(h - 1, l, Y, m - 1 - q)[q];
        twist.push_back(R);
        den = lcm128(den, R->den);
      }
    }
    for (auto &[a, b] : spl)
      for (int p = 0; p < m; p++) {
        int r = m - 1 - p;
        if (mode != Y)
          append(p, r, solve(a.h, a.mon, mode, middle - int(mode == DUO)),
                 solve(b.h, b.mon, K));
        if (mode == W)
          append(p, r, solve(a.h, a.mon, K), solve(b.h, b.mon, W));
        if (mode == Y) {
          append(p, r, solve(a.h, a.mon, K), solve(b.h, b.mon, Y, middle));
          for (int t = 0; t < middle; t++) {
            auto &A = solve(a.h, a.mon, DUO, t);
            auto &B = solve(b.h, b.mon, DUO, middle - 1 - t);
            if (p >= int(A.size() - 1) || r >= int(B.size() - 1) ||
                A[p].e.empty() || B[r].e.empty())
              continue;
            inner.push_back({(p + t) % 2, r, &A[p], &B[r]});
            den = lcm128(den, A[p].den * B[r].den);
          }
        }
      }
    // The common denominator accounts for all terms of this
    // coefficient before division by m+1.
    Acc z;
    if (mode == K && !h && m == lim) {
      auto [t, k] = mean(l);
      for (int a = 0; a < N; a++)
        z.add(t, a, a, 0, den * (m + 1) * k);
    }
    if (mode == Y)
      for (auto x : R->e)
        if (x.f < Q)
          for (int a = 0; a < N; a++)
            z.add(x.t, a * N + x.a, a * N + x.b, x.f,
                  den / R->den * (m + 1) * x.coeff);
    for (auto x : top.e)
      for (int i = 0; i < 3; i++)
        if (num(x.t, i)) {
          I v = x.coeff * (den / top.den) * num(x.t, i);
          if (mode == DUO) {
            z.add(x.t - basis[i] + (basis[i] << 15), x.a, x.b, x.f, v);
          } else if (mode != Y) {
            for (auto a : prev_edge[i][x.a])
              z.add(x.t - basis[i], a.state, x.b, combine(x.f, a.mark),
                    v * a.coeff);
          } else {
            for (auto a : next_edge[i][x.a / N])
              if (a.mark < Q)
                z.add(x.t - basis[i], N * a.state + x.a % N, x.b,
                      combine(x.f, a.mark), -v * a.coeff);
          }
        }
    // The two prefix variables are set equal only after reversal.
    for (int r = 0; r < int(twist.size()); r++)
      for (auto [i, j, k, sg] : eps)
        for (auto x : twist[r]->e) {
          for (auto a : next_edge[k][x.a / N])
            if (a.state == x.a % N)
              for (auto b : prev_edge[j][x.b / N]) {
                int f = combine(x.f, a.mark);
                if (f >= 0)
                  z.add((x.t & 32767) + (x.t >> 15) + basis[i], b.state,
                        x.b % N, combine(f, b.mark),
                        -4 * sg * (r + 1) * ((m - 1 - r) % 2 ? -1 : 1) *
                            (den / twist[r]->den) * x.coeff * a.coeff *
                            b.coeff);
              }
        }
    // Cut inside the second prefix in the two-segment equation.
    for (auto [odd, r, a, b] : inner) {
      I v = den / (a->den * b->den) * (r + 1) * (odd ? 1 : -1);
      for (auto [i, j, k, sg] : eps)
        for (auto x : a->e)
          if (x.f < Q)
            for (auto t : next_edge[j][x.b])
              if (t.mark < Q) {
                int f = combine(x.f, t.mark);
                if (f < 0)
                  continue;
                for (auto y : b->e)
                  if (y.f < Q)
                    z.add(x.t + y.t + basis[i] + (basis[k] << 15),
                          N * t.state + y.a, N * x.a + y.b, combine(f, y.f),
                          sg * v * x.coeff * t.coeff * y.coeff);
              }
    }
    for (auto [p, r, a, b] : prods) {
      I scale = den / (a->den * b->den);
      for (auto [i, j, k, sg] : eps) {
        I w = sg * (r + 1) * scale;
        if (mode == DUO) {
          for (auto x : a->e)
            for (auto y : b->ak[k][x.b]) {
              int f = combine(x.f, y.f);
              if (f >= 0 && f < Q)
                z.add(x.t + y.t + basis[i] + (basis[j] << 15), x.a, y.b, f,
                      w * x.coeff * y.coeff);
            }
        } else if (mode != Y) {
          for (int s = 0; s < N; s++)
            for (auto x : a->ak[j][s])
              for (auto y : b->ak[k][x.b]) {
                int f = combine(x.f, y.f);
                if (f >= 0)
                  z.add(x.t + y.t + basis[i], s, y.b, f, w * x.coeff * y.coeff);
              }
        } else {
          // In the first term a = K_p and b = Y_r.
          // In the second exchange p,r and the assignments.
          for (auto y : b->e) {
            int l = y.a / N;
            for (auto t : next_edge[k][l])
              if (t.mark < Q) {
                int f = combine(t.mark, y.f);
                if (f < 0)
                  continue;
                for (auto x : a->by_row[t.state])
                  if (x.f < Q) {
                    int g = combine(f, x.f);
                    if (g < 0)
                      continue;
                    for (auto u : next_edge[j][x.b])
                      if (u.mark < Q)
                        z.add(x.t + y.t + basis[i], N * u.state + y.a % N, y.b,
                              combine(g, u.mark),
                              w * (p % 2 ? -1 : 1) * x.coeff * y.coeff *
                                  t.coeff * u.coeff);
                  }
              }
            for (auto t : next_edge[j][l])
              if (t.mark < Q) {
                int f = combine(t.mark, y.f);
                if (f < 0)
                  continue;
                for (auto x : a->ak[k][y.b % N])
                  if (x.f < Q)
                    z.add(x.t + y.t + basis[i], N * t.state + y.a % N,
                          N * (y.b / N) + x.b, combine(f, x.f),
                          -sg * (p + 1) * scale * y.coeff * x.coeff * t.coeff);
              }
          }
        }
      }
    }
    z.finish(out[m], den * (m + 1), mode == K || mode == W);
  }
  return out;
}
void emit(int h, string m, string shift, int reversal) {
  int balance = 0;
  for (char i : shift + m)
    balance += symbols[i][1] - symbols[i][2];
  if (balance)
    return;
  int n = 3 * h + degree(m) + degree(shift);
  if (!n)
    return;
  int k = shift.size();
  int mul = 1;
  if (k == 2 && shift[0] == shift[1])
    mul = 2;
  string both = shift + m;
  auto &a = solve(h, both, K)[0];
  Block empty;
  auto &b = shift.empty() && h <= reversal ? solve(h, m, W)[0] : empty;
  I klog[NUM_MARKS] = {}, wlog[NUM_MARKS] = {};
  for (auto x : a.e)
    if (x.a == x.b)
      klog[x.f] += x.coeff;
  for (auto x : b.e)
    if (x.a == x.b && x.f < Q)
      wlog[x.f] += x.coeff;
  string mon;
  for (char j : m)
    mon += symbols[j];
  if (mon.empty())
    mon = "-";
  for (int i = 0; i < NUM_MARKS; i++) {
    if (!klog[i] && !wlog[i])
      continue;
    string s;
    string op[] = {"L", "D", "DD", "V", "a", "44", "a4", "34", "b3", "D33"};
    int g = mul * (i == SS || i == QQ || i == DQQ ? 2 : 1);
    if (k == 0)
      s = op[i];
    if (k == 1) {
      if (i == QQ || i == QFOUR || i == DQQ)
        continue;
      if (i < Q)
        s = string(1, "abcv"[i]) + to_string(shift[0]);
      if (i == Q)
        s = to_string(shift[0]) + "3";
      if (i == FOUR)
        s = to_string(shift[0]) + "4";
      if (i == DQ)
        s = "D" + to_string(shift[0]) + "3";
    }
    if (k == 2) {
      if (i >= Q)
        continue;
      s = (i == PLAIN ? string() : op[i]) + to_string(shift[0]) +
          to_string(shift[1]);
    }
    // Minus the two derivatives for mixed marker entries. One
    // ordinary derivative gives a single-gaugino log.
    if (k + (i == Q || i == DQ || i == FOUR      ? 1
             : i == QQ || i == DQQ || i == QFOUR ? 2
                                                 : 0) ==
        2)
      g = -g;
    assert(!s.empty());
    cout << h << " " << mon << " " << s << " "
         << frac(-g * klog[i], 2 * n * a.den) << " "
         << frac(-g * wlog[i], 2 * n * b.den) << "\n";
  }
}

int main() {
  edges();
  for (int n = 2; n <= 6; n++)
    for (int i = 0; i <= n; i++)
      for (int j = 0; j <= n - i; j++)
        symbols.push_back(to_string(i) + to_string(j) + to_string(n - i - j));
  int hi, rev, shifts;
  string word;
  while (cin >> hi >> rev >> shifts >> word) {
    assert(0 <= hi && hi <= 12 && rev <= hi && 0 <= shifts && shifts <= 2);
    string m;
    if (word != "-") {
      assert(word.size() % 3 == 0);
      for (size_t i = 0; i < word.size(); i += 3) {
        auto it = find(symbols.begin() + 3, symbols.end(), word.substr(i, 3));
        assert(it != symbols.end());
        auto id = it - symbols.begin();
        if (rev >= 0)
          assert(((*it)[0] + (*it)[1] + (*it)[2]) % 2 == 0);
        m += char(id);
      }
      assert(is_sorted(m.begin(), m.end()) && m.size() <= 8);
    }
    for (int h = max(int(m.size()) - 1, 0); h <= hi; h++) {
      emit(h, m, "", rev);
      if (shifts > 0)
        for (int j = 0; j < 3; j++) {
          emit(h, m, string(1, j), rev);
          if (shifts == 2)
            for (int k = j; k < 3; k++)
              emit(h, m, string(1, j) + string(1, k), rev);
        }
    }
    cout.flush();
    // Keep the memory bound independent of the number of requests.
    for (auto &table : data_s)
      table.clear();
  }
  assert(cin.eof());
}
