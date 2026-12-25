#include "paths.hpp"
map<Shape, Info> info;
vector<Shape> diagrams;
int cap, fold, unitary;
vector<Vertex> nodes;
vector<vector<Local>> links;
void read_tables(const char *name) {
  FILE *f = fopen(name, "r");
  assert(f);
  auto read = [&]() {
    int n;
    assert(fscanf(f, "%d", &n) == 1);
    return n;
  };
  cap = read();
  P = read();
  fold = read();
  unitary = read();
  assert(P == 251 || P == 239);
  int n = read();
  nodes.resize(n);
  links.resize(n, vector<Local>(n));
  for (int i = 0; i < n; i++) {
    auto &a = nodes[i];
    a.flip = read();
    a.dist = read();
    a.twist.resize(n);
    for (int count = read(); count; count--) {
      int j = read(), h = read(), m = read();
      a.step.emplace_back(j, h);
      nodes[j].incoming.emplace_back(i, h);
      auto &z = a.twist[j];
      if (!h)
        z = Mat(m, m);
      assert(z.n == m && h < m);
      for (int k = 0; k < m; k++)
        z[k][h] = centre(read());
    }
  }
  while (true) {
    int i = read();
    if (i < 0)
      break;
    int k = read(), h = read(), w = read();
    Local &L = links[i][k];
    for (auto [j, r] : nodes[i].step)
      for (auto [v, s] : nodes[j].step)
        if (v == k)
          L.steps.emplace_back(j, r, s);
    assert(h == int(L.steps.size()) && w == nodes[i].count(k));
    L.T = Mat(h, h);
    L.B = Mat(h, w);
    for (int j = 0; j < h; j++) {
      for (int u = 0; u < h; u++)
        L.T[j][u] = centre(read());
      for (int u = 0; u < w; u++)
        L.B[j][u] = centre(read());
    }
  }
  for (int n = read(); n; n--) {
    Shape t;
    for (int m = read(); m; m--)
      t.push_back(read());
    auto &a = info[t];
    diagrams.push_back(t);
    a.terminal = read();
    for (size_t i = 0; i < nodes.size(); i++)
      a.mult.push_back(read());
    for (int i = 0; i <= degree(t); i++) {
      int x = read(), y = read();
      a.counts.emplace_back(x, y);
    }
  }
  int v;
  assert(fscanf(f, "%d", &v) == EOF);
  fclose(f);
}
int ntab(const Shape &t) {
  static map<Shape, int> memo;
  if (!len(t))
    return 1;
  int &q = memo[t];
  if (!q)
    for (int i : corners(t))
      q = mod(q + ntab(drop(t, i)));
  assert(q);
  return q;
}
using GrowKey = tuple<Shape, Shape, int>;
static map<GrowKey, vector<Shape>> growth;
static void collect(vector<Shape> &out, const Shape &t, Shape &s, int k,
                    int start) {
  if (!k) {
    out.push_back(s);
    while (!out.back().empty() && !out.back().back())
      out.back().pop_back();
    return;
  }
  for (int i = start; i + k <= len(t); i++) {
    if (s[i] == t[i] || (i && s[i] == s[i - 1]))
      continue;
    ++s[i];
    collect(out, t, s, k - 1, i + 1);
    --s[i];
  }
}
const vector<Shape> &grow(const Shape &s, const Shape &t, int n) {
  auto [it, created] = growth.try_emplace({s, t, n});
  if (created) {
    assert(inside(s, t));
    Shape v = s;
    v.resize(len(t));
    collect(it->second, t, v, n, 0);
  }
  return it->second;
}
using Strip = map<Shape, Pair>;
using Lines = map<tuple<Shape, Shape, bool>, Strip>;
static Lines strips;
static Shape conjugate(const Shape &s) {
  Shape t(width(s, 0), 0);
  for (int x : s)
    for (int j = 0; j < x; j++)
      t[j]++;
  return t;
}
static const Strip &strip(const Shape &s, const Shape &t, bool anti) {
  auto [it, added] = strips.try_emplace({s, t, anti});
  Strip &out = it->second;
  if (!added)
    return out;
  if (!anti) {
    Shape u = conjugate(t);
    for (auto &[v, g] : strip(conjugate(s), u, true)) {
      Shape w = v;
      for (char &i : w)
        i = u[i] - 1;
      out[w] = {mod(g.first * g.second), 1};
    }
    return out;
  }
  assert(vertical(s, t));
  Shape v;
  for (int i = 0; i < len(t); i++)
    if (t[i] > width(s, i))
      v += char(i);
  out[v] = {1, 1};
  vector<Shape> todo{v};
  int z = 0;
  while (!todo.empty()) {
    v = todo.back();
    todo.pop_back();
    auto [e, d] = out.at(v);
    z = mod(z + e * d);
    for (int j = 0; j + 1 < len(v); j++) {
      int a = v[j], b = v[j + 1];
      if (a >= b || t[a] == t[b])
        continue;
      Shape q = v;
      swap(q[j], q[j + 1]);
      int k = content(t, b) - content(t, a);
      Pair f = {-e, centre(-d * (k + 1) * inv(k - 1))};
      auto [r, fresh] = out.emplace(q, f);
      if (fresh)
        todo.push_back(q);
      else
        assert(f == r->second);
    }
  }
  z = inv(z);
  for (auto &[w, p] : out)
    p.second = centre(p.second * z);
  return out;
}
static Strip lift(const Shape &s, const Shape &u, const Shape &t, bool a,
                  bool b) {
  Strip out;
  for (auto &[x, c] : strip(s, u, a))
    for (auto &[y, e] : strip(u, t, b))
      out[x + y] = {centre(c.first * e.first), centre(c.second * e.second)};
  return out;
}
static map<tuple<Shape, Shape, int, int>, map<Shape, Pair>> splits;
const map<Shape, Pair> &split(const Shape &s, const Shape &t, int i, int j) {
  auto [it, added] = splits.try_emplace({s, t, i, j});
  auto &out = it->second;
  if (!added || !vertical(s, t))
    return out;
  assert(degree(t) == degree(s) + i + j);
  const Strip &st = strip(s, t, true);
  int z = 0;
  for (const Shape &u : grow(s, t, i))
    if (vertical(u, t)) {
      auto lines = lift(s, u, t, true, true);
      int e = 0, d = 0;
      for (auto &[v, b] : lines) {
        auto a = st.at(v);
        e = mod(e + a.first * b.second);
        d = mod(d + a.second * b.first);
      }
      for (auto &[v, b] : lines)
        assert(!mod(st.at(v).first - e * b.first));
      out[u] = {centre(e), centre(d)};
      z = mod(z + e * d);
    }
  assert(centre(z) == 1);
  return out;
}
static map<Shape, int> move_blocks(const Shape &s, const Strip &input, int i,
                                   int j) {
  map<Shape, int> v;
  for (auto &[a, b] : input)
    v[a] = b.first;
  for (int r = 0; r < j; r++)
    for (int k = r + i - 1; k >= r; k--) {
      map<Shape, int> next;
      for (auto &[q, f] : v)
        if (f) {
          int x = q[k], y = q[k + 1];
          int d = width(s, y) - y - width(s, x) + x + (x == y);
          for (int u = 0; u < k; u++)
            d += (q[u] == y) - (q[u] == x);
          int b = inv(d);
          next[q] = centre(next[q] + f * b);
          if (abs(d) > 1) {
            Shape w = q;
            swap(w[k], w[k + 1]);
            next[w] = centre(next[w] + f * (1 - b));
          }
        }
      v.swap(next);
    }
  return v;
}
static int coeff(const map<Shape, int> &state, const Strip &strip, bool full) {
  int h = 0;
  for (auto &[v, c] : strip) {
    auto a = state.find(v);
    if (a != state.end())
      h = mod(h + a->second * c.second);
  }
  if (full)
    for (auto &[v, c] : strip) {
      auto a = state.find(v);
      assert(!mod((a == state.end() ? 0 : a->second) - h * c.first));
    }
  return centre(h);
}
using ExchangeKey = tuple<Shape, Shape, Shape, Shape, int, int>;
static map<ExchangeKey, int> exchanges;
int exchange(const Shape &s, const Shape &u, const Shape &t, const Shape &r,
             int i, int j) {
  auto key = ExchangeKey(s, u, t, r, i, j);
  auto it = exchanges.find(key);
  if (it != exchanges.end())
    return it->second;
  auto v = move_blocks(s, lift(s, u, t, true, true), i, j);
  for (const auto &w : grow(s, t, j))
    if (vertical(w, t))
      exchanges[{s, u, t, w, i, j}] = coeff(v, lift(s, w, t, true, true), true);
  return exchanges.at(key);
}
// As in tr1(...)[1], move the spectator block past the new slots.
// Positive i is a vertical strip, negative i is a horizontal strip.
static map<ExchangeKey, int> sending;
int transport(const Shape &s, const Shape &u, const Shape &t, const Shape &r,
              int i, int j) {
  auto [it, added] = sending.try_emplace({s, u, t, r, i, j});
  if (added) {
    auto v = move_blocks(s, lift(s, r, t, true, i > 0), j, abs(i));
    it->second = coeff(v, lift(s, u, t, i > 0, true), false);
  }
  return it->second;
}
void flush_slots() {
  sending.clear();
  exchanges.clear();
  splits.clear();
  strips.clear();
  growth.clear();
}
