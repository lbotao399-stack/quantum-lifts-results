#pragma once
#include "delete.hpp"
#include "splitflow.hpp"
vector<Rule> insertion[64];
void readins() {
  ifstream f("in" + to_string(P));
  int i, a, b, h;
  while (f >> i && i > 0) {
    f >> a >> b >> h;
    insertion[i].push_back({i, a, b, centre(h)});
  }
  assert(f);
}
map<pair<State, int>, Poly> takeOne(const Part &t, const Part &s,
                                    const Poly &X) {
  map<pair<State, int>, Poly> out;
  for (auto &[w, A] : X) {
    int prev = 0;
    for (int i : w) {
      if (prev == i)
        continue;
      prev = i;
      if (toolBytes > (240ull << 20))
        clear_tools();
      auto q = remove_one(w, i);
      int a = before(w, i) + (1 - odd(i)) * after(w, i) +
              odd(i) * (multiplicity(w, i) - 1);
      int z = sign(a) * multiplicity(w, i);
      for (auto &[l, e] : expose(w, {t, 0}, i)) {
        if (!inside(l.s, s))
          continue;
        assert(l.j == J(i));
        auto X = e.E.m ? mm(e.E, A) : Mat(A.row(e.p, e.n));
        if (X.any())
          out[{l, i}].emplace(q, scale(std::move(X), z * hs(l.s, s, t)));
      }
    }
  }
  return out;
}
using Closed = map<pair<Part, int>, Poly>;
struct Components {
  Poly raw;
  Closed closed;
};
Components changeSlot(const Part &t, const Part &s, const Part &u,
                      const Poly &X) {
  assert(inside(s, t) && degree(t) == degree(s) + 1 && vertical(s, u) &&
         degree(u) == degree(s) + 2);
  Components y;
  for (auto &[key, v] : takeOne(t, s, X)) {
    auto &[start, i] = key;
    auto &r = start.s;
    int k = widthw(i);
    if (G[i].name == 'L') {
      auto &g = hook(r, u, 1);
      int h = find(g.u.begin(), g.u.end(), s) - g.u.begin();
      assert(h < int(g.u.size()));
      for (int q = 0; q < g.n(); q++)
        polyadd(y.closed[{r, q}], v, k * g.D[q][h]);
      continue;
    }
    for (auto &rule : insertion[i]) {
      int a = rule.a, b = rule.b;
      int h = rec[1][J(i)][J(a)][J(b)][0][J(i)][J(b)];
      // The recoupling embeds spin zero in start x (a x b).
      if (!h)
        continue;
      for (auto &[p, w, f] : branch(r, s, u, widthw(b) - 1, 1)) {
        if (!horizontal(r, p))
          continue;
        assert(degree(w) - degree(r) == widthw(a) - 1);
        Poly tmp;
        State middle{p, J(b)};
        append(tmp, v, start, middle, a, centre(centre(h * f) * rule.f));
        append(y.raw, tmp, middle, {u, 0}, b, 1);
      }
    }
  }
  compact(y.raw);
  for (auto &[a, x] : y.closed)
    compact(x);
  return y;
}
int numcols(const Poly &x) { return x.empty() ? 0 : x.begin()->second.n; }
void zeroOperator(const Poly &X, const Part &t) {
  if (X.empty())
    return;
  State v{t, 0};
  auto a = layout(X);
  auto W = pack(a, X, numcols(X));
  auto u = shadow(v, a, 3);
  auto B = mm(assemble(v, a, u, 3), W);
  if (B.any()) {
    auto v = unpack(u, B);
    cerr << "closure failed " << serial(t) << " " << v.size() << endl;
    int n = 0;
    for (auto &[w, q] : v) {
      cerr << disp(w) << " " << q.m << " " << q.n << " rank "
           << Factor(Mat(q)).r << endl;
      if (++n >= 4)
        break;
    }
    abort();
  }
}
Poly actop(const Part &t, const Poly &x, int op) {
  if (x.empty())
    return {};
  auto src = layout(x);
  auto dst = shadow({t, 0}, src, op);
  auto A = assemble({t, 0}, src, dst, op);
  return unpack(dst, mm(A, pack(src, x, numcols(x))));
}
void testclass(const Part &u, int p, const Components &v) {
  auto w = actop(u, v.raw, 0);
  assert(actop(u, v.raw, 2).empty());
  for (auto &[a, x] : v.closed) {
    auto &[s, k] = a;
    int h = degree(u) - degree(s) - 1;
    auto f = Loop(s, h, 1, 0, x).get(u);
    polyadd(w, f[k], sign(p - 1));
    auto E = actop(s, x, 0);
    zeroOperator(E, s);
  }
  compact(w);
  zeroOperator(w, u);
}
