#include "deform.hpp"
// The two leading pieces of the substitution on one-hook lifts.
// Length 13 uses all inputs. Length 14 needs only the displayed subset.
int length0;
using LinesV = map<Shape, int>;
inline void inc(int &x, int y) { x = centre(x + y); }
LinesV moveone(const Part &base, LinesV x, int pos) {
  LinesV y;
  for (auto &[v, f] : x)
    if (f) {
      int i = v[pos], j = v[pos + 1],
          a = width(base, j) - j - width(base, i) + i + (i == j);
      for (int m = 0; m < pos; m++)
        a += (v[m] == j) - (v[m] == i);
      inc(y[v], f * inv(a));
      if (abs(a) > 1) {
        auto w = v;
        swap(w[pos], w[pos + 1]);
        inc(y[w], f * (1 - inv(a)));
      }
    }
  return y;
}
LinesV appendpair(LinesV x, const Part &w, const Part &t, const Part &u) {
  LinesV y;
  int k = which(w, t);
  for (auto &[a, f] : x)
    if (f && a.back() == k) {
      for (auto &[v, h] : strip(w, u, true))
        inc(y[a.substr(0, a.size() - 1) + v], h.first * f);
    }
  return y;
}
LinesV unpackhook(const Part &s, const Part &t, int l) {
  auto &g = hook(s, t, 1);
  LinesV out;
  for (int i = 0; i < int(g.u.size()); i++)
    for (auto &[p, h] : lift(s, g.u[i], t, false, true))
      inc(out[p], g.E[i][l] * h.first);
  return out;
}
int packhook(const Part &s, const Part &t, int q, int l, const LinesV &x) {
  auto &g = hook(s, t, q);
  int f = 0;
  for (int i = 0; i < int(g.u.size()); i++)
    inc(f, g.D[l][i] * coeff(x, lift(s, g.u[i], t, false, true), false));
  return f;
}
struct Lifted {
  int n = 0;
  Poly x;
  Closed closed;
};
map<Part, Lifted> covers;
Lifted &one(const Part &t) {
  auto [it, fresh] = covers.try_emplace(t);
  auto &out = it->second;
  if (!fresh)
    return out;
  int p = degree(t) - length0;
  assert(p == 1 || p == 2);
  auto &p1 = readplane(t, p);
  auto &p2 = readplane(t, p + 1);
  Mat B(p2.n(), 0);
  vector<tuple<Part, int, int>> l;
  for (auto &[k, S] : parents_of(t, 1, 2))
    for (auto &s : S) {
      if (!filesystem::exists(fname(s, p - 1, "base")))
        continue;
      auto &p0 = readplane(s, p - 1);
      if (!p0.h())
        continue;
      auto X = unpack(p0.w, p0.R);
      auto a = Loop(s, k, 1, 0, X).get(t);
      for (int j = 0; j < int(a.size()); j++) {
        l.emplace_back(s, j, B.n);
        B = hcat(B, pack(p2.w, a[j], p0.h()));
      }
    }
  Mat constraints = mm(p2.L, B);
  // Requiring zero spectator rows avoids the double positive hook.
  if (length0 == 14)
    for (auto &[s, j, c] : l) {
      auto &a = readplane(s, p - 1);
      for (auto &[w, z] : a.w)
        if (packet(w).second.size()) {
          Mat V(constraints.m + z.n, B.n);
          V.row(0, constraints.m).assign(constraints);
          V.sub(constraints.m, c, z.n, a.h()).assign(a.R.row(z.x, z.n));
          constraints = std::move(V);
        }
    }
  auto K = Factor(std::move(constraints)).kernel();

  out.n = p1.h() + K.n;
  if (!out.n)
    return out;
  Mat X(p1.R);
  if (K.n) {
    Section H;
    H.read(t, p + 1);
    X = hcat(X, scale(H(mm(B, K)), sign(p)));
    for (auto &[s, j, c] : l) {
      auto &a = readplane(s, p - 1);
      Mat D(a.h(), out.n);
      D.col(p1.h(), K.n).assign(K.row(c, a.h()));
      if (D.any())
        out.closed[{s, j}] = unpack(a.w, mm(a.R, D));
    }
  }
  out.x = unpack(p1.w, X);
  testclass(t, p, {out.x, out.closed});
  return out;
}
// The removed slot belongs to the open factor. Move it beyond all
// three hook slots, restrict to w, then move the new pair to its site.
void onopen(Closed &out, const Part &s, const Part &t, const Part &w,
            const Part &u, int l, const Poly &X) {
  auto V = unpackhook(s, t, l);
  for (auto &a : remove_boxes(s, 1)) {
    if (!inside(a, w))
      continue;
    LinesV x;
    for (auto &[p, f] : V)
      x[Shape(1, char(which(a, s))) + p] = f;
    for (int m = 0; m < 3; m++)
      x = moveone(a, x, m);
    x = appendpair(x, w, t, u);
    for (int i = 0; i < 2; i++)
      for (int m = 2 + i; m >= i; m--)
        x = moveone(a, x, m);
    for (auto &r : grow(a, u, 2)) {
      auto &g = hook(r, u, 1);
      if (!g.n())
        continue;
      LinesV Y;
      for (auto &[p, h] : strip(a, r, true))
        for (auto &[v, f] : x)
          if (v.substr(0, 2) == p)
            inc(Y[v.substr(2)], f * h.second);
      for (int j = 0; j < g.n(); j++) {
        int z = packhook(r, u, 1, j, Y);
        if (!z)
          continue;
        auto b = changeSlot(s, a, r, X);
        assert(b.closed.empty());
        polyadd(out[{r, j}], b.raw, z);
      }
    }
  }
}
// Act on one of the three slots in V times wedge^2. The three
// cyclic boundary relations express two pairs as single times triple.
void onhook(Closed &out, const Part &s, const Part &t, const Part &w,
            const Part &u, int l, const Poly &X) {
  if (!inside(s, w))
    return;
  auto V = unpackhook(s, t, l);
  auto A = moveone(s, moveone(s, V, 0), 1);
  auto B = moveone(s, V, 1);
  A = appendpair(A, w, t, u);
  B = appendpair(B, w, t, u);
  V = appendpair(V, w, t, u);
  // a b x y -> y x a b - x y a b
  A = moveone(s, moveone(s, moveone(s, moveone(s, A, 1), 0), 2), 1);
  auto Z = moveone(s, A, 0);
  for (auto &[v, h] : A)
    inc(Z[v], -h);
  for (auto &[v, h] : B)
    inc(Z[v], h);
  for (auto &[v, h] : V)
    inc(Z[v], -h);
  for (int j = 0; j < hook(s, u, 2).n(); j++) {
    int z = sign(degree(s) - (length0 - 2)) * packhook(s, u, 2, j, Z);
    if (z)
      polyadd(out[{s, j}], X, z);
  }
}
void check(const Part &u) {
  int rows = 0;
  map<pair<Part, int>, int> layout;
  int onecount = 0;
  for (int q = 1; q <= 2; q++)
    for (auto &[k, S] : parents_of(u, q, q == 1 && length0 == 14 ? 4 : 2))
      for (auto &s : S) {
        if (!filesystem::exists(fname(s, degree(u) - length0 - q, "base")))
          continue;
        auto &a = readplane(s, degree(u) - length0 - q);
        for (int j = 0; j < hook(s, u, q).n(); j++)
          if (a.h()) {
            layout[{s, j}] = rows;
            rows += a.h();
            if (q == 1)
              onecount = rows;
          }
      }
  if (!rows)
    return;
  Mat R(rows, 0);
  Part a = u;
  for (int i = 0; i < len(u); i++)
    for (int j = i + 1; j < len(u); j++) {
      a = u;
      --a[i];
      --a[j];
      if (!is_sorted(a.rbegin(), a.rend()))
        continue;
      while (a.size() && !a.back())
        a.pop_back();
      for (int m = 0; m <= len(a); m++) {
        if (m && width(a, m - 1) <= width(a, m))
          continue;
        auto t = a;
        if (m == len(t))
          t += char(0);
        ++t[m];
        if (!filesystem::exists(fname(t, degree(t) - length0, "base")))
          continue;
        auto &b = one(t);
        if (!b.n)
          continue;
        Closed C;
        for (int size = 2; size <= 2 * (length0 - 12); size += 2)
          for (auto &[r, derivative] : differentiate(t, b.x, size * 6 + 5)) {
            if (!inside(r, a))
              continue;
            auto &g = hook(r, u, 1);
            int k = find(g.u.begin(), g.u.end(), a) - g.u.begin();
            assert(k < int(g.u.size()));
            for (int j = 0; j < g.n(); j++)
              polyadd(C[{r, j}], derivative,
                      size * sign(degree(t) - length0) * hs(r, a, t) *
                          g.D[j][k]);
          }
        if (getenv("CHECK")) {
          auto old = changeSlot(t, a, u, b.x).closed;
          for (auto &[key, W] : C)
            polyadd(old[key], W, -1);
          for (auto &[key, W] : old) {
            compact(W);
            assert(W.empty());
          }
        }
        for (auto &[key, X] : b.closed) {
          auto &[s, l] = key;
          onopen(C, s, t, a, u, l, X);
          onhook(C, s, t, a, u, l, X);
        }
        Mat Y(rows, b.n);
        for (auto &[key, W] : C) {
          auto &[s, l] = key;
          int h = degree(u) - degree(s), k = h - (h % 2 ? 1 : 2);
          if (!filesystem::exists(fname(s, degree(s) - length0 + k, "base"))) {
            compact(W);
            assert(W.empty());
            continue;
          }
          auto &p = readplane(s, degree(s) - length0 + k);
          compact(W);
          zeroOperator(actop(s, W, 0), s);
          if (p.h())
            Y.row(layout.at(key), p.h()).assign(mm(p.L, pack(p.w, W, b.n)));
        }
        R = hcat(R, Y);
      }
    }
  if (length0 == 13) {
    cout << "mixed " << serial(u) << " " << rows << " " << Factor(Mat(R)).r
         << " " << R.n << " " << now() << endl;
    return;
  }
  int j = Factor(Mat(R.row(onecount, rows - onecount))).r;
  cout << "mixed2 " << serial(u) << " " << onecount << " "
       << Factor(Mat(R)).r - j << " " << rows - onecount << " " << j << " "
       << R.n << " " << now() << endl;
}
int main(int argc, char **argv) {
  input(argv[1]);
  directory = argv[2];
  readins();
  readloop();
  length0 = atoi(argv[3]);
  assert(length0 == 13 || length0 == 14);
  for (int i = 4; i < argc; i++)
    check(part(argv[i]));
}
