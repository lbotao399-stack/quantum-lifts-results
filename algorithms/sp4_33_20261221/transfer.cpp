// Transfer the full relation, including the off-diagonal map on the
// homotopy. Every source is checked before projection to cohomology.
#include "cross.hpp"
#include "hook.hpp"
int tests, ordinary_tests;

using Steps = vector<Part>;
using Key2 = tuple<Part, Part, Part, Shape>;
using Combination = map<Steps, int>;
map<Key2, Combination> combinations;
// Adjacent exchange on the added boxes in the seminormal basis.
void transpose1(const Part &s, map<Shape, int> &M, int k) {
  map<Shape, int> N;
  for (auto &[q, f] : M)
    if (f) {
      int x = q[k], y = q[k + 1];
      int d = width(s, y) - y - width(s, x) + x + (x == y);
      for (int u = 0; u < k; u++)
        d += (q[u] == y) - (q[u] == x);
      int b = inv(d);
      N[q] = centre(N[q] + f * b);
      if (abs(d) > 1) {
        Shape w = q;
        swap(w[k], w[k + 1]);
        N[w] = centre(N[w] + f * (1 - b));
      }
    }
  M.swap(N);
}
// Move the last alternating pair into two distinct pieces.
const Combination &hterms(const Part &s, const Part &w, const Part &u,
                          const Shape &sizes) {
  auto [it, added] = combinations.try_emplace({s, w, u, sizes});
  auto &out = it->second;
  if (!added)
    return out;
  int m = degree(sizes);
  assert(m == degree(u) - degree(s));
  if (len(sizes) < 2)
    return out;
  auto X = lift(s, w, u, false, true);
  map<Shape, int> total;
  for (int i = 0, p = 0; i < len(sizes); p += sizes[i++]) {
    for (int j = i + 1, q = p + sizes[i]; j < len(sizes); q += sizes[j++]) {
      map<Shape, int> C;
      for (auto &[v, e] : X)
        C[v] = e.first;
      for (int h = m - 2; h > p; h--)
        transpose1(s, C, h - 1);
      for (int h = m - 1; h > q; h--)
        transpose1(s, C, h - 1);
      for (auto &[v, f] : C)
        if (f)
          total[v] = centre(total[v] + f * sizes[i] * sizes[j]);
    }
  }
  for (auto &[path, f] : total)
    if (f) {
      Steps order = {s};
      int pos = 0;
      for (int k : sizes) {
        Part t = order.back();
        for (int a = 0; a < k; a++) {
          int i = path[pos++];
          if (i == len(t))
            t += char(0);
          assert(i < len(t));
          ++t[i];
        }
        if (!horizontal(order.back(), t))
          break;
        order.push_back(t);
      }
      if (order.size() == sizes.size() + 1)
        out[order] = centre(out[order] + f);
    }
  // Independent one-break calculation using the hook branching table.
  if (len(sizes) == 2) {
    map<Part, int> expected;
    for (auto &[p, w0, f] : branch(s, w, u, sizes[1] - 1, 1)) {
      if (horizontal(s, p))
        expected[p] = centre(expected[p] + sizes[0] * sizes[1] * f);
    }
    for (auto &[v, h] : out) {
      if (expected[v[1]] != h)
        cerr << "h mismatch " << serial(s) << " " << serial(w) << " "
             << serial(u) << " " << serial(sizes) << " via " << serial(v[1])
             << ": " << expected[v[1]] << " vs " << h << endl;
      assert(expected[v[1]] == h);
      expected.erase(v[1]);
      tests++;
    }
    for (auto &[v, h] : expected)
      assert(!h);
  }
  return out;
}

Mat compute_piece(const Shape &r, const Shape &v, const Steps &order, int x,
                  int y) {
  int m = basis(r, {order.front(), 0}).n;
  Mat out(basis(v, {order.back(), 0}).n, m);
  auto visit = [&](auto &&self, const Shape &a, int i, int j, int M) -> Mat {
    State t{order[i], j};
    if (abs(M) > j)
      return {};
    if (!i) {
      auto &H = calculate(r, order.front(), a, j);
      int expected = opens(r) - legs(r) - (opens(a) - opens(r));
      if (H.n)
        assert(M == expected);
      return Mat(H);
    }
    Mat res;
    int k = degree(order[i]) - degree(order[i - 1]);
    for (auto [g, z, q] :
         term[k][i == 1 ? x : 1][i + 1 == (int)order.size() ? y : 1]) {
      if (!multiplicity(a, g))
        continue;
      auto &ex = expose(a, t, g);
      auto b = remove_one(a, g);
      int prev = M - (J(g) - z);
      for (auto &[state, F] : ex) {
        if (state.s != order[i - 1] || abs(prev) > state.j)
          continue;
        int c = centre(q * cgout[state.j][J(g)][j][j - M][z]);
        if (!c)
          continue;
        Mat X = self(self, b, i - 1, state.j, prev);
        if (!X.n)
          continue;
        assert(F.n == X.m && X.n == m);
        if (!res.n)
          res = Mat(basis(a, t).n, m);
        if (F.D.m)
          addmul(res, F.D, X, c);
        else
          res.row(F.p, F.n).plus(X, c);
      }
    }
    return res;
  };
  return visit(visit, v, order.size() - 1, 0, 0);
}

Mat insertion(const Shape &r, const Part &s, const Part &w, const Part &u,
              const Shape &v, int y) {
  int k = degree(u) - degree(s);
  Mat E(basis(v, {u, 0}).n, basis(r, {s, 0}).n);
  auto visit = [&](auto &&self, Shape sizes, int n) -> void {
    if (n == 0) {
      if (len(sizes) < 2)
        return;
      for (auto &[order, h] : hterms(s, w, u, sizes))
        if (h) {
          auto X = compute_piece(r, v, order, 0, y);
          if (X.n)
            E.view().plus(X, h);
        }
      return;
    }
    if (len(sizes) >= ncuts + 1)
      return;
    // All interior pieces have two y ends.
    for (int j = 1; j <= n; j++)
      if (sizes.empty() || j == n || !(j % 2))
        self(self, sizes + char(j), n - j);
  };
  visit(visit, {}, k);
  return E;
}

// With ordinary paths this ordered-composition recursion must reproduce T.
void check0(const Shape &a, const Part &t, const Shape &v) {
  if (G[a.back()].name == 'L')
    return;
  int i = a.back(), k = widthw(i);
  Shape r = remove_one(a, i);
  Mat Y(basis(v, {t, 0}).n, basis(a, {t, 0}).n);
  for (auto &[start, e] : expose(a, {t, 0}, i)) {
    auto &s = start.s;
    auto visit = [&](auto &&self, Steps order, Part b, int left,
                     int f) -> void {
      if (!left) {
        auto Z = compute_piece(r, v, order, 0, G[i].name == 'B');
        if (Z.n)
          addframe(Y, Z, e, f);
        return;
      }
      for (int j = 1; j <= left; j++) {
        if (order.size() > 1 && j != left && j % 2)
          continue;
        for (auto &u : remove_boxes(t, left - j)) {
          if (!horizontal(b, u))
            continue;
          Steps next = order;
          next.push_back(u);
          int c = centre(f * hs(b, u, t));
          self(self, next, u, left - j, c);
        }
      }
    };
    visit(visit, {s}, s, k, 1);
  }
  auto &W = calculate(a, t, v, 0);
  if ((Y.any() && (!W.n || W.buf != Y.buf)) || (W.n && W.any() && !Y.any())) {
    cerr << "Mismatch at " << serial(t) << " " << disp(a) << " to " << disp(v)
         << endl;
    cerr << Y.m << "x" << Y.n << " vs " << W.m << "x" << W.n << endl;
    for (int z = 0; z < min(int(Y.size()), 30); z++)
      cerr << int(Y.buf[z]) << "|" << (W.n ? int(W.buf[z]) : 0) << " ";
    cerr << endl;
    abort();
  }
  ordinary_tests++;
}
void run(const Part &u) {
  tests = ordinary_tests = 0;
  directory = "part2-raw";
  Plane B;
  B.read(u, 0);
  auto delta = File(fname(u, 0, "delta"), false).matrix();
  File f("sub" + serial(u), false);
  assert(f.integer() == P);
  auto pre = f.matrix();
  auto T = expand(u, 0, "part", "-raw");
  directory = "part1-raw";
  Plane orig;
  orig.read(u, 1);
  for (auto &[w, a] : orig.w)
    for (auto &[v, b] : B.w) {
      auto x = w;
      for (auto &i : x)
        i = code1[int(i)];
      check0(x, u, v);
    }

  auto &A = orig;
  Mat Z = mm(T, mm(A.L, pre)), H(B.n(), pre.n);
  int count = f.integer();
  for (int l = 0; l < count; l++) {
    auto t = f.shape(), w = f.shape();
    auto X = f.matrix();
    directory = "part1";
    Plane D;
    D.read(t, 1);
    assert(X.m == D.n());
    if (filesystem::exists("part2-raw/" + serial(t) + "-0.base")) {
      auto C = expand(t, 0, "part", "-raw");
      directory = "part1-raw";
      Plane U;
      U.read(t, 1);
      assert(!mm(C, mm(U.L, X)).any());
    }
    for (auto &[raw, pos] : D.w) {
      auto W = X.row(pos.x, pos.n);
      if (!W.any())
        continue;
      Shape a = raw;
      for (auto &c : a)
        c = code1[int(c)];
      assert(legs(a) == 1 && opens(a) == 6 && basis(a, {t, 0}).n == pos.n);
      int prev = 0;
      for (int i : a)
        if (i != prev) {
          prev = i;
          if (G[i].name == 'L')
            continue;
          auto r = remove_one(a, i);
          for (auto &[state, e] : expose(a, {t, 0}, i)) {
            auto &s = state.s;
            if (!inside(s, w))
              continue;
            int c = centre(hs(s, w, t) * multiplicity(a, i));
            if (!c)
              continue;
            auto R = e.E.m ? mm(e.E, W) : Mat(W.row(e.p, e.n));
            if (!R.any())
              continue;
            for (auto &[v, q] : B.w) {
              auto h = insertion(r, s, w, u, v, G[i].name == 'B');
              if (h.any())
                addmul(H.row(q.x, q.n), h, R, c);
            }
          }
        }
    }
    memo.clear();
    clear_frames();
  }
  // B.L changes from word order to the actual section order. Keep the
  // unreordered contraction as a negative control.
  Mat control(H);
  control.view().plus(Z, 1);
  int bad = Factor(mm(delta, control)).r;
  H = mm(B.L, H);
  Mat Q = mm(delta, H), L = mm(delta, Z);
  int rank = Factor(Mat(Q)).r;
  assert(rank == Factor(Mat(L)).r);
  Q.view().plus(L, 1);
  assert(!Q.any());
  H.view().plus(Z, 1);
  assert(!mm(delta, H).any());
  cout << "transfer " << serial(u) << " " << pre.n << " " << rank << " "
       << Factor(Mat(H)).r << " " << bad << " " << ordinary_tests << " "
       << tests << endl;
}
int main(int argc, char **argv) {
  readall();
  ncuts = 5;
  for (int i = 1; i < argc; i++)
    run(part(argv[i]));
}
