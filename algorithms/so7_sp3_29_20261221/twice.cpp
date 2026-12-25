#include "deform.hpp"
#ifdef SYMPLECTIC
map<Key, Mat> lower;
Poly circle(const Part &s, const Part &u, int ell, const Poly &X) {
  Poly out;
  auto &g = hook(s, u, 1);
  int k = degree(u) - degree(s) - 1;
  int i = 0;
  for (int j : basic)
    if (G[j].k == k && G[j].name == 'B')
      i = j;
  assert(i);
  for (int j = 0; j < int(g.u.size()); j++) {
    auto &w = g.u[j];
    int coeff = centre(-2 * g.E[j][ell]);
    if (!coeff)
      continue;
    for (auto &rule : insertion[i]) {
      int a = rule.a, b = rule.b;
      for (auto &[p, w0, f] : branch(s, w, u, widthw(b) - 1, 1)) {
        if (!horizontal(s, p))
          continue;
        Poly temp;
        append(temp, X, {s, 0}, {p, 0}, a, centre(coeff * f) * rule.f);
        append(out, temp, {p, 0}, {u, 0}, b, 1);
      }
    }
  }
  compact(out);
  return out;
}

#endif
// Keep the one-positive-hook coordinates after two odd Taylor substitutions.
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

  assert(p == 1);
  auto &a = readplane(t, p);
  int n = 0;
  vector<Mat> raw;

  map<pair<Part, int>, vector<Mat>> closed;
  for (auto &[k, S] : parents_of(t, 1, 4)) {
    for (auto &r : S) {
      if (!filesystem::exists(fname(r, 0, "base")))
        continue;
      auto &v = readplane(r, 0);
      if (!v.h())
        continue;
      for (int l = 0; l < hook(r, t, 1).n(); l++)
        closed[{r, l}] = {};
    }
  }
  for (int i = 0; i < len(t); ++i)
    for (int j = i + 1; j < len(t); ++j) {
      Part w = t;
      --w[i];
      --w[j];
      if (!is_sorted(w.rbegin(), w.rend()))
        continue;
      while (!w.empty() && !w.back())
        w.pop_back();
      for (int k = 0; k <= len(w); k++) {
        if (k && width(w, k - 1) <= width(w, k))
          continue;
        Part u = w;
        if (k == len(w))
          u += char(0);
        ++u[k];
        if (!filesystem::exists(fname(u, 0, "base")))
          continue;
        auto &b = readplane(u, 0);
        if (!b.h())
          continue;
        auto X = unpack(b.w, b.R);
        auto C = changeSlot(u, w, t, X);
        auto chk = actop(t, C.raw, 0);
        n += b.h();
        raw.push_back(tr(pack(a.w, C.raw, b.h())));
        for (auto &[key, Q] : C.closed) {
          auto &[r, l] = key;
          auto &h = readplane(r, 0);
          auto M = pack(h.w, Q, b.h());
          assert(mm(h.R, mm(h.L, M)).buf == M.buf);

#ifdef SYMPLECTIC
          polyadd(chk, circle(r, t, l, Q), 1);
#else
          polyadd(chk, Loop(r, degree(t) - degree(r) - 1, 1, 0, Q).get(t)[l],
                  1);
#endif
          assert(!M.any() || closed.count(key));
        }
        compact(chk);
        zeroOperator(chk, t);
        for (auto &[key, q] : closed) {
          auto &[r, l] = key;
          auto &h = readplane(r, 0);
          q.push_back(tr(pack(h.w, C.closed[key], b.h())));
        }
      }
    }
  if (!n)
    return out;
  auto X = tr(rowstack(raw, a.n()));
  map<pair<Part, int>, Mat> Y;
  for (auto &[key, v] : closed) {
    auto &r = key.first;
    auto &h = readplane(r, 0);
    auto T = tr(rowstack(v, h.n()));
    Y[key] = std::move(T);
  }
  out.n = n;
  out.x = unpack(a.w, X);
  for (auto &[key, T] : Y)
    if (T.any())
      out.closed[key] = unpack(readplane(key.first, 0).w, T);
  return out;
}
// The removed slot belongs to the open factor. Move it beyond all
// hook slots, restrict to w, then move the new pair to its site.
void onopen(Closed &out, const Part &s, const Part &t, const Part &w,
            const Part &u, int l, const Poly &X) {
  auto V = unpackhook(s, t, l);
  for (auto &a : remove_boxes(s, 1)) {
    if (!inside(a, w))
      continue;
    LinesV x;
    for (auto &[p, f] : V)
      x[Shape(1, char(which(a, s))) + p] = f;
    for (int m = 0; m < degree(t) - degree(s); m++)
      x = moveone(a, x, m);
    x = appendpair(x, w, t, u);
    for (int i = 0; i < 2; i++)
      for (int m = degree(t) - degree(s) - 1 + i; m >= i; m--)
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

        polyadd(out[{r, j}], b.raw, z);
      }
    }
  }
}
void check(const Part &u) {
  int rows = 0;
  map<pair<Part, int>, int> layout;

  for (int q = 1; q <= 1; q++)
    for (auto &[k, S] : parents_of(u, q, q == 1 && length0 == 12 ? 4 : 2))
      for (auto &s : S) {
        if (!filesystem::exists(fname(s, degree(u) - length0 - q, "base")))
          continue;
        auto &a = readplane(s, degree(u) - length0 - q);
        for (int j = 0; j < hook(s, u, q).n(); j++)
          if (a.n()) {
            layout[{s, j}] = rows;
            rows += a.n();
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
        Closed C = changeSlot(t, a, u, b.x).closed;
        for (auto &[key, X] : b.closed) {
          auto &[s, l] = key;
          onopen(C, s, t, a, u, l, X);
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

          if (p.n())
            Y.row(layout.at(key), p.n()).assign(pack(p.w, W, b.n));
        }
        R = hcat(R, Y);
      }
    }
  int open = 0;
  vector<Mat> only;
  for (auto &[key, r] : layout) {
    auto &[s, l] = key;
    auto &a = readplane(s, 1);
    Mat block(R.row(r, a.n()));
    auto X = unpack(a.w, block);
    auto T = actop(s, actop(s, X, 0), 3);
    compact(T);
    if (!T.empty()) {

      auto U = pack(::layout(T), T, R.n);
      only.push_back(std::move(U));
    }
    open += a.h();
  }
  auto K = Factor(rowstack(only, R.n));
  auto Q = mm(R, K.kernel());
  vector<Mat> reduced;
  for (auto &[key, r] : layout) {
    auto &[s, l] = key;
    auto &a = readplane(s, 1);
    auto V = mm(a.L, Q.row(r, a.n()));
    reduced.push_back(V);
  }
  cout << "raw " << serial(u) << " columns " << R.n << " closed " << K.r
       << " open " << Factor(rowstack(reduced, Q.n)).r << " row upper " << open
       << endl;
}
int main(int argc, char **argv) {
  input(argv[1]);
  directory = argv[2];
  readins();
#ifndef SYMPLECTIC
  readloop();
#endif

  length0 = atoi(argv[3]);
  assert(length0 == 10 || length0 == 12);
  for (int i = 4; i < argc; i++)
    check(part(argv[i]));
}
