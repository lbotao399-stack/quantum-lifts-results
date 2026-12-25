#include "rank.hpp"
#include "slots.cpp"
#include <array>
#include <fstream>
// Extend the undotted ordered-pair action to arbitrary packets.
// Keep the intermediate strip when there is more than one choice.
using PathsState = map<Shape, int>;
static map<Shape, int> input_state(const Strip &raw) {
  PathsState v;
  for (auto &[w, e] : raw)
    v[w] = e.first;
  return v;
}
static void adjacent(PathsState &v, const Shape &s, int k) {
  PathsState next;
  for (auto &[q, f] : v)
    if (f) {
      int x = q.at(k), y = q.at(k + 1);
      int d = width(s, y) - y - width(s, x) + x + (x == y);
      for (int u = 0; u < k; u++)
        d += (q[u] == y) - (q[u] == x);
      int b = inv(d);
      next[q] = centre(next[q] + f * b);
      if (abs(d) > 1) {
        Shape t = q;
        swap(t[k], t[k + 1]);
        next[t] = centre(next[t] + f * (1 - b));
      }
    }
  v.swap(next);
}
static const vector<Shape> &endings(const Shape &r, const Shape &end) {
  static map<pair<Shape, Shape>, vector<Shape>> cached;
  auto [it, b] = cached.try_emplace({r, end});
  if (b && inside(r, end)) {
    set<Shape> tmp;
    for (auto &u : grow(r, end, 1))
      for (auto &y : grow(u, end, 1))
        if (horizontal(r, y))
          tmp.insert(y);
    it->second.assign(tmp.begin(), tmp.end());
  }
  return it->second;
}
// The local Taylor action on arbitrary packets in the transposed convention.
struct Term {
  int u, swap, c;
  Shape perm;
};
// Weight 2 times the triangle moment of the surplus slots.
static vector<Term> const &possibilities(int i, int j) {
  static map<Pair, vector<Term>> terms;
  auto [it, newkey] = terms.try_emplace({i, j});
  if (!newkey)
    return it->second;
  auto &v = it->second;
  auto choose = [](int n, int k) {
    int x = 1;
    for (int r = 0; r < k; r++)
      x = x * (n - r) / (r + 1);
    return x;
  };
  auto n2 = [](int n) { return n * (n - 1) / 2; };
  for (int r = 0; r <= 3; r++) {
    int s = 3 - r, L = i - r, R = j - s;
    for (int a = 0; a <= L; a++)
      for (int b = 0; b <= R; b++) {
        int c = L - a, d = R - b, l = a + b, k = c + d, p = l + k;
        int si = n2(L) + L * r + n2(R) + R * s + (1 + r) * R;
        int so = n2(l + 1) + n2(k + 1) + 1 + k + p + k + b * c;
        int wt = 0;
        for (int h = 0; h <= a; h++)
          for (int e = 0; e <= c; e++)
            wt = mod(wt + sign(h + e) * 2 * choose(a, h) * choose(c, e) *
                              inv(1 + h + b) * inv(2 + h + e + b + d));
        wt = centre(wt * sign(1 + si + p + so) * choose(i, r) * choose(j, s));
        wt = centre(wt * choose(L, a) * choose(R, b));
        Shape x, y, z;
        for (int h = 0; h < i; h++)
          (h >= L ? z : h < a ? x : y) += char(h);
        for (int h = 0; h < j; h++)
          (h >= R ? z : h < b ? x : y) += char(h + i);
        if (l <= k)
          v.push_back({l + 1, 0, wt, x + y + z});
        else
          v.push_back({k + 1, 1, wt * sign(l * k), y + x + z});
      }
  }
  return v;
}
static void reorder(PathsState &state, const Shape &s, const Shape &perm) {
  Shape id;
  for (int i = 0; i < len(perm); i++)
    id += char(i);
  for (int i = 0; i < len(perm); i++) {
    auto j = id.find(perm[i]);
    assert(j < id.size() && j >= size_t(i));
    while (j > size_t(i)) {
      adjacent(state, s, int(j) - 1);
      swap(id[j], id[j - 1]);
      --j;
    }
  }
}
static Shape after(const Shape &s, const Shape &seq) {
  Shape v = s;
  for (char x : seq) {
    if (x == len(v))
      v += char(0);
    ++v.at(x);
  }
  return v;
}
static map<Shape, vector<Shape>> rcache;
static const vector<Shape> &remove3(const Shape &z) {
  auto [i, b] = rcache.try_emplace(z);
  if (b) {
    set<Shape> r;
    for (int a : corners(z)) {
      auto x = drop(z, a);
      for (int b : corners(x)) {
        auto y = drop(x, b);
        for (int c : corners(y)) {
          auto u = drop(y, c);
          if (vertical(u, z))
            r.insert(u);
        }
      }
    }
    i->second.assign(r.begin(), r.end());
  }
  return i->second;
}
using LocalMap = map<tuple<Shape, Shape, Shape, int>, Pair>;
static const LocalMap &turns(const Shape &s, const Shape &x, const Shape &z,
                             const Shape &end) {
  static map<tuple<Shape, Shape, Shape, Shape>, LocalMap> cache;
  auto [it, add] = cache.try_emplace({s, x, z, end});
  LocalMap &out = it->second;
  if (!add)
    return out;
  int i = degree(x) - degree(s), j = degree(z) - degree(x), p = i + j - 3;
  if (p < 0)
    return out;
  for (auto &[u, swap, c, perm] : possibilities(i, j)) {
    auto v = input_state(lift(s, x, z, true, true));
    reorder(v, s, perm);
    map<Shape, PathsState> mids;
    for (auto &[a, f] : v)
      if (f) {
        auto q = a.substr(0, p);
        Shape r = after(s, q);
        if (!vertical(r, z) || !inside(r, end))
          continue;
        auto &st = strip(r, z, true);
        int w = st.at(a.substr(p)).second;
        auto &m = mids[r][q];
        m = centre(m + f * w);
      }
    for (auto &[r, g] : mids)
      if (!g.empty()) {
        for (auto &y : endings(r, end)) {
          PathsState t;
          auto &H = strip(r, y, false);
          for (auto &[q, f] : g)
            if (f)
              for (auto &[k, b] : H)
                t[q + k] = centre(f * b.first);
          for (int k = p - 1; k >= 0; --k)
            adjacent(t, s, k);
          for (int k = p; k >= u; --k)
            adjacent(t, s, k);
          for (auto &q : grow(s, y, u))
            if (vertical(q, y)) {
              int f = coeff(t, lift(s, q, y, true, true), false);
              if (!f)
                continue;
              auto &row = out[{r, y, q, u}];
              int &a = swap ? row.second : row.first;
              a = centre(a + f * c);
            }
        }
      }
  }
  return out;
}
struct Fan {
  Paths &in, &out;
  Shape wanted;
  vector<int> cas;
  map<Pair, pair<Mat, Mat>> channels;
  map<tuple<Shape, Shape, Shape, int, Shape>, Mat> store;

  Fan(Paths &H, Paths &V, istream &is) : in(H), out(V), cas(nodes.size()) {
    for (int &v : cas)
      assert(is >> v);
    assert(cas[1] == 12);
  }
  // K for equal output sizes and (1+T)K for unequal sizes.
  const pair<Mat, Mat> &interaction(int a, int c) {
    auto [it, added] = channels.try_emplace({a, c});
    if (!added)
      return it->second;
    Local &l = links[a][c];
    int n = l.T.m;
    Mat A(n, n), K(n, n);
    assert(n);
    for (int k = 0; k < n; k++) {
      A[k][k] = centre(cas[get<0>(l.steps[k])] - cas[a] - 12);
      K[k][k] = centre(cas[c] - cas[a] - 24 - A[k][k]);
    }
    addmul(K, l.T, mm(A, l.T), -1);
    Mat T = mm(l.T, K);
    assert(T.buf == mm(K, l.T).buf);
    Mat KP(K);
    KP.view().plus(T);
    it->second = {std::move(K), std::move(KP)};
    return it->second;
  }
  // Move both active strips through each remaining block,
  // projecting at the other end after the colour edges agree.
  const Mat &pass(const Shape &r, const Shape &z, const Shape &y, int d,
                  const Shape &w) {
    auto [it, add] = store.try_emplace({r, z, y, d, w});
    Mat &M = it->second;
    if (!add)
      return M;

    assert(horizontal(r, y) && degree(y) == degree(r) + 2);
    M = Mat(out.rest(y, d, w).n, in.rest(z, d, w).n);
    if (!M.m || !M.n)
      return M;
    if (w.empty()) {
      assert(M.m == 1 && M.n == 1 && z == in.t && y == out.t);
      M[0][0] = wanted.empty() || r == wanted;
      return M;
    }
    int k = w[0];
    auto &g = out.pull(y, d, w, k);
    for (auto &[input, e] : in.pull(z, d, w, k)) {
      auto &[x, h, j] = input;
      for (auto &v : remove3(x))
        if (vertical(r, v)) {
          int first = exchange(r, z, x, v, 3, k);
          if (!first)
            continue;
          for (auto &[output, f] : g) {
            auto &[q, b, l] = output;
            if (h != b || l != j || !horizontal(v, q))
              continue;
            int second = transport(r, y, q, v, -2, k);
            if (!second)
              continue;
            auto &u = pass(v, x, q, b, w.substr(1));
            if (u.any())
              addmul(M, f.D, mm(u, e.E), first * second);
          }
        }
    }
    return M;
  }

  // W is the input with both edges exposed. Its rows are all
  // prefix coordinates and the spectator-tail index varies fastest.
  void active(const Shape &s, int a, const Shape &x, int b, int h,
              const Shape &z, int d, int l, const Shape &w, int i, int j,
              int scale, View W, Matrices &dst) {

    if (!W.any())
      return;
    auto &lab = links[a][d];
    auto &ch = interaction(a, d);
    int col = lab.find(b, h, l);
    for (auto &[local, tg] : turns(s, x, z, out.t)) {
      if (!tg.first && !tg.second)
        continue;
      auto &[r, y, q, u] = local;
      const Mat &E = pass(r, z, y, d, w);
      if (!E.any())
        continue;
      Mat X = mm(W, tr(E));
      if (!X.any())
        continue;

      int v = i + j - 1 - u;
      int f = scale;
      Shape a2 = v > 1 ? add_one(w, v) : w;
      Shape target = u > 1 ? add_one(a2, u) : a2;
      if (!dst.count(target))
        continue;
      if (u > 1)
        f *= sign(passed(target, u) * (u - 1));
      if (v > 1)
        f *= sign(passed(a2, v) * (v - 1));
      auto &T = ch.first;
      const auto &p = out.layout(target).entry;
      for (int row = 0; row < T.m; row++) {
        int g =
            centre(f * mod(tg.first * T[row][col] +
                           tg.second * (ch.second[row][col] - T[row][col])));
        if (!g)
          continue;
        auto [c, m, n] = lab.steps[row];
        Key key = u > 1 ? Key{s, a} : v > 1 ? Key{q, c} : Key{y, d};
        if (!p.count(key))
          continue;
        auto t = p.at(key);
        if (u == 1 && !dim(q, c))
          continue;
        Mat Z;
        if (u == 1) {
          auto e = one(q, c, which(s, q));
          Z = mm(single(e, s, a, c, m), X);
          if (v == 1) {
            auto e2 = one(y, d, which(q, y));
            Z = mm(single(e2, q, c, d, n), Z);
          }
        } else
          Z = Mat(X);
        if (v > 1) {
          auto &tails = out.pull(q, c, a2, v);
          auto e = tails.find({y, d, n});
          if (e == tails.end())
            continue;
          Z = mm(Z, tr(e->second.D));
          if (u > 1) {
            auto &first = out.pull(s, a, target, u);
            auto e2 = first.find({q, c, m});
            if (e2 == first.end())
              continue;
            Z = mm(Z, tr(e2->second.D));
          }
        }
        View M{dst.at(target)[t.x], t.n, t.h, t.h};
        M.plus(Z, g);
      }
    }
  }

  Matrices run(const Matrices &src, int Y, int filter = 0) {
    auto dst = zeros(out.spaces(Y), 1);
    for (auto &[w, C] : src)
      if (C.any()) {
        int singles = Y - len(w);
        for (int i = 1; i <= (w.empty() ? 0 : w.back()); i++)
          for (int j = max(i, 2); j <= w.back(); j++) {
            if (filter && filter != 10 * i + j)
              continue;
            int mi = i == 1 ? singles : multiplicity(w, i),
                mj = multiplicity(w, j);
            int count = i == j ? mi * (mi - 1) / 2 : mi * mj;
            if (!count)
              continue;
            Shape v = i == 1 ? w : remove_one(w, i), rem = remove_one(v, j);
            if (i > 1)
              count *= sign((i - 1) * passed(w, i));
            count *= sign((j - 1) * passed(v, j));
            for (auto &[r, p] : in.layout(w).entry) {
              auto &[q, c] = r;
              View M{C[p.x], p.n, p.h, p.h};
              if (!M.any())
                continue;
              if (i == 1) {
                for (auto &[head, e] : in.pull(q, c, w, j)) {
                  auto &[z, d, l] = head;
                  if (len(z) < 3)
                    continue;
                  Mat X = mm(M, tr(e.E));
                  if (!X.any())
                    continue;
                  for (int k : corners(q)) {
                    Shape s = drop(q, k);
                    auto pre = one(q, c, k);
                    int f = centre(mod(ntab(s) * inv(ntab(q))) * count);
                    for (auto [a, h, start, n] : index1(s, c).choices) {
                      Mat W = mm(pre->E.row(start, n), X);
                      active(s, a, q, c, h, z, d, l, rem, i, j, f, W, dst);
                    }
                  }
                }
              } else {
                for (auto &[first, e] : in.pull(q, c, w, i)) {
                  auto &[x, b, h] = first;
                  Mat X = mm(M, tr(e.E));
                  if (!X.any())
                    continue;
                  for (auto &[second, h2] : in.pull(x, b, v, j)) {
                    auto &[z, d, l] = second;
                    if (len(z) < 3)
                      continue;
                    Mat W = mm(X, tr(h2.E));
                    active(q, c, x, b, h, z, d, l, rem, i, j, count, W, dst);
                  }
                }
              }
            }
          }
      }
    return dst;
  }
};
