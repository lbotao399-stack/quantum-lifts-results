#pragma once
#include "slots.cpp"
#include <iostream>
#include <fstream>
#include <functional>
using namespace std;
struct Letter {
  int k, spin, p;
  char name;
};
struct Rule {
  int i, a, b, f;
};
int rec[2][22][2][2][22][22][22];
Letter G[64];
vector<int> basic;
vector<Rule> rules[4][64];
inline int odd(int a) { return G[a].p & 1; }
inline int widthw(int a) { return G[a].k; }
inline int J(int a) { return G[a].spin; }
void input(const string &s) {
  ifstream f(s);
  int n;
  assert(f >> P >> n);
  assert(P == 251 || P == 239);
  for (int r = 0; r < n; r++) {
    int i;
    f >> i;
    auto &t = G[i];
    f >> t.k >> t.name >> t.spin >> t.p;
    if (t.k > 0)
      basic.push_back(i);
  }
  assert(is_sorted(basic.begin(), basic.end()));
  int k;
  while (f >> k && k != -1) {
    int i, a, b, q;
    f >> i >> a >> b >> q;
    rules[k][i].push_back({i, a, b, centre(q)});
  }
  while (f >> k && k != -1) {
    int a, b, c, d, r, u, q;
    f >> a >> b >> c >> d >> r >> u >> q;
    rec[k][a][b][c][d][r][u] = centre(q);
  }
  assert(f);
}

using Part = Shape;
struct State {
  Part s;
  int j;
  bool operator<(const State &b) const {
    return s < b.s || (s == b.s && j < b.j);
  }
  bool operator==(const State &b) const { return s == b.s && j == b.j; }
};
string label(State x) { return serial(x.s) + "." + to_string(x.j); }
string disp(const Shape &w) {
  string s;
  for (int i : w)
    s += string(1, G[i].name) + to_string(widthw(i));
  return s;
}
const vector<Part> &remove_boxes(const Part &t, int k) {
  static map<pair<Part, int>, vector<Part>> dd;
  auto [it, add] = dd.try_emplace({t, k});
  auto &v = it->second;
  if (add) {
    Part u = t;
    auto gen = [&](auto &&self, int i, int r) -> void {
      if (!r) {
        Part s = u;
        while (!s.empty() && !s.back())
          s.pop_back();
        v.push_back(std::move(s));
        return;
      }
      if (i == len(t))
        return;
      for (int j = 0; j <= min(int(t[i]) - width(t, i + 1), r); j++) {
        u[i] = t[i] - j;
        self(self, i + 1, r - j);
      }
      u[i] = t[i];
    };
    gen(gen, 0, k);
  }
  return v;
}
int crossing(const Part &s, const Part &u, const Part &t, const Part &v, int i,
             int j) {
  auto key = make_tuple(s, u, t, v, -i - 1, -j - 1);
  auto it = exchanges.find(key);
  if (it != exchanges.end())
    return it->second;
  if (i <= 1 && j <= 1) {
    if (!i || !j)
      return 1;
    int x = which(s, u), y = which(u, t);
    int h = content(t, y) - content(u, x);
    return centre(u == v ? inv(h) : 1 - inv(h));
  }
  auto lifted = move_blocks(s, lift(s, u, t, false, false), i, j);
  for (auto &q : remove_boxes(t, i))
    if (horizontal(s, q)) {
      exchanges[{s, u, t, q, -i - 1, -j - 1}] =
          coeff(lifted, lift(s, q, t, false, false), true);
    }
  return exchanges.at(key);
}
int sw(const State &s, const State &u, const State &t, const State &v, int i,
       int j) {
  int f = rec[0][s.j][J(i)][J(j)][t.j][u.j][v.j];
  return f ? centre(f * crossing(s.s, u.s, t.s, v.s, widthw(i), widthw(j))) : 0;
}
int cutfactor(const State &s, const State &u, const State &t, int i, int j,
              int h) {
  int f = rec[1][s.j][J(i)][J(j)][t.j][J(h)][u.j];
  if (!f)
    return 0;
  if (widthw(i) && widthw(j)) {
    auto key = make_tuple(s.s, t.s, -widthw(i), -widthw(j));
    auto [it, add] = splits.try_emplace(key);
    if (add) {
      const auto &st = strip(s.s, t.s, false);
      int z = 0;
      for (auto &q : remove_boxes(t.s, widthw(j)))
        if (horizontal(s.s, q)) {
          auto sub = lift(s.s, q, t.s, false, false);
          int h = 0;
          for (auto &[v, o] : sub)
            h = mod(h + st.at(v).first);
          for (auto &[v, o] : sub)
            assert(!mod(st.at(v).first - h * o.first));
          it->second[q] = {centre(h), 1};
          z = mod(z + h);
        }
      assert(centre(z) == 1);
    }
    f = centre(f * it->second.at(u.s).first);
  }
  return f;
}
struct Pos {
  int x = 0, n = 0;
};
struct Lift {
  Mat E, D;
};
using Pull = map<State, Lift>;
struct Basis {
  int n = 0;
  Mat E, D;
  map<State, Pos> ranges;
  map<int, Pull> ops;
};
static size_t toolBytes = 0, basisBytes = 0;
using BK = pair<Shape, State>;
static map<BK, Basis> bases;
static double makeSeconds = 0;
void compress(Mat &q, Basis &b) {
  int m = q.m;
  if (m < 96)
    assert(mm(q, q).buf == q.buf);
  Factor f{Mat(q)};
  int n = b.n = f.r;
  int t = 0;
  for (int i = 0; i < m; i++)
    t += q[i][i];
  assert(!mod(t - n));
  if (!n || n == m)
    return;
  b.E = select_cols(q, f.cols);
  f.A.clear();
  f.rows.resize(n);
  b.D = mm(invert(select_rows(b.E, f.rows)), select_rows(q, f.rows));
  assert(mm(b.D, b.E).view().isId());
  basisBytes += b.D.size() + b.E.size();
}
static vector<State> parents(const State &t, int a) {
  vector<State> p;
  for (auto &q : remove_boxes(t.s, widthw(a)))
    for (int j = abs(t.j - J(a)); j <= t.j + J(a); j++)
      p.push_back({q, j});
  return p;
}
Basis &basis(const Shape &w, const State &t) {
  auto [it, add] = bases.try_emplace({w, t});
  Basis &b = it->second;
  if (!add)
    return b;
  if (t.j > len(w))
    return b;
  if (w.empty()) {
    b.n = t.s.empty() && !t.j;
    return b;
  }
  if (w.back() == 7 && len(t.s) > 3)
    return b;
  int i = w.back(), r = multiplicity(w, i);
  Shape q = w.substr(0, w.size() - 1);
  int off = 0;
  for (auto &u : parents(t, i)) {
    int n = basis(q, u).n;
    if (n) {
      b.ranges[u] = {off, n};
      off += n;
    }
  }
  if (!off || r == 1) {
    b.n = off;
    return b;
  }
  if (off > 12000)
    cerr << "large symmetrizer " << disp(w) << " " << label(t) << " " << off
         << endl;
  Mat M = eye(off);
  struct Seg {
    State u;
    Pos x, z;
    Basis *f;
  };
  map<State, vector<Seg>> ls;
  for (auto &[u, x] : b.ranges) {
    auto &a = basis(q, u);
    for (auto &[s, p] : a.ranges)
      ls[s].push_back({u, x, p, &a});
  }
  double start = now();
  for (auto &[s, v] : ls)
    for (auto &x : v)
      for (auto &y : v) {
        int f = sw(s, x.u, t, y.u, i, i) * sign(odd(i)) * (r - 1);
        if (!f)
          continue;
        int n = x.z.n;
        assert(n == y.z.n);
        View H = M.sub(y.x.x, x.x.x, y.x.n, x.x.n);
        auto &E = x.f->E;
        auto &D = y.f->D;
        if (!E.m && !D.m) {
          for (int j = 0; j < n; j++) {
            auto &z = H[y.z.x + j][x.z.x + j];
            z = centre(z + f);
          }
        } else if (!E.m)
          H.col(x.z.x, n).plus(D.col(y.z.x, n), f);
        else if (!D.m)
          H.row(y.z.x, n).plus(E.row(x.z.x, n), f);
        else
          addmul(H, D.col(y.z.x, n), E.row(x.z.x, n), f);
      }
  int z = inv(r);
  for (auto &a : M.buf)
    a = centre(z * a);
  compress(M, b);
  makeSeconds += now() - start;
  return b;
}
using Words = map<Shape, Pos>;
int dim(const Words &v) {
  if (v.empty())
    return 0;
  auto q = v.rbegin()->second;
  return q.x + q.n;
}
void assign(Words &v, const State &t) {
  int n = 0;
  for (auto it = v.begin(); it != v.end();) {
    int m = basis(it->first, t).n;
    if (!m)
      it = v.erase(it);
    else {
      it->second = {n, m};
      n += m;
      ++it;
    }
  }
}
int before(const Shape &w, int h) {
  int s = 0;
  for (int i : w)
    if (i < h)
      s += odd(i);
  return s;
}
int after(const Shape &w, int h) {
  int s = 0;
  for (int i : w)
    if (i > h)
      s += odd(i);
  return s;
}
Shape change(Shape v, const Rule &q) {
  v = remove_one(v, q.i);
  v = add_one(v, q.a);
  if (q.b)
    v = add_one(v, q.b);
  return v;
}
template <class Fn> void transitions(const Shape &w, int op, Fn fn) {
  int prev = 0;
  for (int i : w)
    if (i != prev) {
      prev = i;
      for (auto &r : rules[op][i])
        fn(r, change(w, r));
    }
}
// Piece of a direct sum, or the retraction and inclusion after a projector.
struct Edge {
  int dim = 0, n = 0, p = 0;
  Mat I, R;
  View E{}, D{};
  Edge() = default;
  Edge(Basis &b, Pos r) : dim(b.n), n(r.n), p(r.x) {
    if (b.E.m) {
      E = b.E.row(p, n);
      D = b.D.col(p, n);
    }
  }
  Edge(int d, int m) : dim(d), n(m), I(n, d), R(d, n) {
    E = I.view();
    D = R.view();
  }
  Edge(Edge &&) = default;
};
using Tails = map<State, Edge>;
map<tuple<Shape, State, int>, Tails> transfers;
double propagate = 0;
void intro(View out, const Edge &v, const Edge &z, const Edge &u, int coef,
           bool forward) {
  if (!coef)
    return;
  assert(z.n == v.n && u.n == z.dim);
  // forward v.D z.E u.E, reverse u.D z.D v.E
  View V = v.D, U = u.E, B = z.E;
  if (!forward) {
    V = v.E;
    U = u.D;
    B = z.D;
  }
  if (!v.D.m) {
    out = forward ? out.row(v.p, v.n) : out.col(v.p, v.n);
  }
  if (!u.E.m) {
    out = forward ? out.col(u.p, u.n) : out.row(u.p, u.n);
  }
  if (!B.m) {
    if (!U.m)
      out = forward ? out.col(z.p, z.n) : out.row(z.p, z.n);
    else
      U = forward ? U.row(z.p, z.n) : U.col(z.p, z.n);
  }
  if (!forward)
    swap(V, U);
  View a[3];
  int k = 0;
  for (auto &t : {V, B, U})
    if (t.m)
      a[k++] = t;
  if (k == 0) {
    assert(out.m == out.n);
    for (int i = 0; i < out.m; i++)
      out[i][i] = centre(out[i][i] + coef);
  } else if (k == 1)
    out.plus(a[0], coef);
  else if (k == 2)
    addmul(out, a[0], a[1], coef);
  else if (a[0].m * a[1].n < a[1].m * a[2].n)
    addmul(out, mm(a[0], a[1]), a[2], coef);
  else
    addmul(out, a[0], mm(a[1], a[2]), coef);
}
const Tails &expose(const Shape &w, const State &t, int j) {
  auto &b = basis(w, t);
  auto [it, add] = transfers.try_emplace({w, t, j});
  Tails &out = it->second;
  if (!add || !b.n)
    return out;
  int i = w.back();
  if (i == j) {
    for (auto &[s, v] : b.ranges)
      out.try_emplace(s, b, v);
    return out;
  }
  Shape q = remove_one(w, i), v = remove_one(w, j);
  vector<pair<State, Basis *>> target;
  for (auto &r : parents(t, j)) {
    auto &d = basis(v, r);
    if (!d.n)
      continue;
    target.push_back({r, &d});
    out.try_emplace(r, b.n, d.n);
    toolBytes += 2ull * d.n * b.n;
  }
  for (auto &[u, x] : b.ranges) {
    Edge e(b, x);
    for (auto &[s, z] : expose(q, u, j)) {
      for (auto &[r, d] : target) {
        auto it = d->ranges.find(s);
        if (it == d->ranges.end())
          continue;
        auto &k = out.at(r);
        Edge f(*d, it->second);
        intro(k.E, f, z, e, sw(s, u, t, r, j, i), true);
        intro(k.D, f, z, e, sw(s, r, t, u, i, j), false);
      }
    }
  }
  return out;
}
void clear_tools() {
  transfers.clear();
  toolBytes = 0;
}
void clear_frames() {
  clear_tools();
  bases.clear();
  basisBytes = 0;
  flush_slots();
}
void pairadd(View out, const Edge &z, const Edge &g, const Edge &q, int h) {
  // out += z.D g.D q.E
  assert(z.n == g.dim && g.n == q.n && out.m == z.dim && out.n == q.dim);
  View a = z.D, b = g.D, c = q.E;
  if (!a.m)
    out = out.row(z.p, z.n);
  if (!b.m) {
    if (!a.m)
      out = out.row(g.p, g.n);
    else
      a = a.col(g.p, g.n);
  }
  if (!c.m)
    out = out.col(q.p, q.n);
  View u[3];
  int k = 0;
  for (auto &x : {a, b, c})
    if (x.m)
      u[k++] = x;
  if (!k) {
    assert(out.m == out.n);
    for (int i = 0; i < out.m; i++)
      out[i][i] = centre(out[i][i] + h);
  } else if (k == 1)
    out.plus(u[0], h);
  else if (k == 2)
    addmul(out, u[0], u[1], h);
  else if (a.m * b.n < b.m * c.n)
    addmul(out, mm(a, b), c, h);
  else
    addmul(out, a, mm(b, c), h);
}
int dsign(const Shape &w, const Rule &r) {
  int i = r.i, l = r.a, h = r.b;
  int a = before(w, i) + (1 - odd(i)) * after(w, i) +
          odd(i) * (multiplicity(w, i) - 1);
  Shape q = remove_one(w, i);
  a += odd(l) * after(q, l);
  if (h)
    a += odd(h) * after(add_one(q, l), h);
  return centre(sign(a) * multiplicity(w, i) * r.f);
}
void step(View dst, const Shape &w, const State &t, const Rule &r,
          const Shape &v) {
  int i = r.i, l = r.a, h = r.b;
  int f = dsign(w, r);
  auto &X = expose(w, t, i);
  if (!h) {
    auto &Y = expose(v, t, l);
    for (auto &[s, g] : X) {
      auto it = Y.find(s);
      assert(it != Y.end());
      auto &z = it->second;
      Edge id;
      id.n = id.dim = z.n;
      pairadd(dst, z, id, g, f);
    }
  } else {
    auto u = add_one(remove_one(w, i), l);
    for (auto &[b, z] : expose(v, t, h)) {
      for (auto &[s, g] : expose(u, b, l)) {
        auto it = X.find(s);
        if (it == X.end())
          continue;
        int coef = centre(f * cutfactor(s, b, t, l, h, i));
        if (coef)
          pairadd(dst, z, g, it->second, coef);
      }
    }
  }
}

Mat assemble(const State &t, const Words &src, const Words &dst, int op) {
  Mat H(dim(dst), dim(src));
  for (auto &[w, a] : src) {
    transitions(w, op, [&](const Rule &r, const Shape &v) {
      auto it = dst.find(v);
      if (it == dst.end())
        return;
      auto b = it->second;
      if (toolBytes > (256ull << 20))
        clear_tools();
      step(H.sub(b.x, a.x, b.n, a.n), w, t, r, v);
    });
  }
  return H;
}
Words shadow(const State &t, const Words &src, int op) {
  Words to;
  for (auto &[w, a] : src)
    transitions(w, op, [&](const Rule &r, const Shape &v) { to[v]; });
  assign(to, t);
  return to;
}
using Signature = pair<Shape, Shape>;
Signature packet(const Shape &w) {
  Shape u, v;
  for (int i : w) {
    if (G[i].name == 'L')
      v += char(G[i].k);
    else if (G[i].k > 1)
      u += char(G[i].k);
  }
  return {u, v};
}
using Grade = map<Signature, Words>;
int width(const Grade &g) {
  int n = 0;
  for (auto &[s, v] : g)
    n += dim(v);
  return n;
}
Grade grade(const State &t, int p, int n = 12) {
  Grade g;
  int d = degree(t.s);
  Shape b;
  // The length may have been exhausted with only closed loops remaining.
  auto rec = [&](auto &&self, int start, int m, int r, int h) -> void {
    if (h < 0 || r < 0 || m < h || m < 0 || r > 2 * h)
      return;
    if (m == 0) {
      if (!r && !h)
        g[packet(b)][b];
      return;
    }
    for (int j = start; j < int(basic.size()); j++) {
      int i = basic[j], k = G[i].k;
      if (k > m)
        break;
      b += char(i);
      self(self, j, m - k, r - G[i].p, h - (G[i].name != 'L'));
      b.pop_back();
    }
  };
  rec(rec, 0, d, p, n + p);
  for (auto it = g.begin(); it != g.end();) {
    assign(it->second, t);
    if (it->second.empty())
      it = g.erase(it);
    else
      ++it;
  }
  return g;
}
