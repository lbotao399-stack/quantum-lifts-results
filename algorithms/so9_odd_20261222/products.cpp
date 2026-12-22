#include "backward.hpp"
#include "exchange.hpp"
#include "lower.hpp"
Mat kron(const Mat &a, int n) {
  Mat y(a.m * n, a.n * n);
  for (int i = 0; i < a.m; i++)
    for (int j = 0; j < a.n; j++)
      for (int h = 0; h < n; h++)
        y[i * n + h][j * n + h] = a[i][j];
  return y;
}
using Layout = map<Key, int>;
int numRows(const Layout &a) {
  int n = 0;
  for (auto &[key, z] : a) {
    auto &s = key.first;
    n = max(n, z + readplane(s, 1).n());
  }
  return n;
}
Mat singlePart(Part s, Part t, int k, int l, const Family &f, const Layout &a) {
  auto w = listChannels(s, t, k);
  int n = w.size() * f.h;
  Mat Y(numRows(a), n);
  for (int j = 0; j < w.size(); j++) {
    auto &c = w[j];
    int q = degree(s);
    if (q + k < 10)
      continue;
    auto &m = readplane(c.u, 1);
    Poly v;
    for (int h = max(1, 10 - q); h <= k; h++) {
      if (h + q - 10 >= int(f.term.size()))
        continue;
      auto X = Loop(s, k, 1, h, f.term[q + h - 10]).get(c.u);
      polyadd(v, X[c.i], 1);
    }
    if (!v.empty())
      Y.sub(a.at({c.u, c.j}), j * f.h, m.n(), f.h).assign(pack(m.w, v, f.h));
  }
  return Y;
}

Mat direct(Part s, Part t, int k, int l, const Family &f) {
  auto w = listChannels(s, t, k);
  int n = w.size() * f.h;
  auto &p = readplane(t, 2);
  static Projected proj(t, p);
  Mat Y(p.h(), n);
  int q = degree(s);
  for (int start = 0; start < w.size();) {
    Part u = w[start].u;
    int ni = hook(s, u, 1).n(), nj = hook(u, t, 1).n(), width = ni * f.h;
    for (int i = 0; i < ni; i++)
      for (int j = 0; j < nj; j++) {
        auto c = w[start + i * nj + j];
        assert(c.u == u && c.i == i && c.j == j);
      }
    Mat Z(p.h(), width * nj);
    for (int m = max(1, 10 - q - k); m <= l; m++) {
      Poly X;
      for (int h = max(1, 10 - q - m); h <= k; h++) {
        if (q + h + m - 10 >= int(f.term.size()))
          continue;
        auto U = Loop(s, k, 1, h, f.term[q + h + m - 10]).get(u);
        assert(ni == U.size());
        for (int i = 0; i < ni; i++)
          for (auto &[a, B] : U[i]) {
            auto [it, fresh] = X.try_emplace(a, B.m, width);
            it->second.col(i * f.h, f.h).plus(B);
          }
      }
      compact(X);
      if (X.empty())
        continue;
      Mat T(p.h(), width * nj);
      ReverseProduct(u, l, 1, m, X).all(proj, T);
      if (k == 2 && l == 2 && s == D && start == 0) {
        auto V = Loop(u, l, 1, m, X).get(t);
        for (int j = 0; j < nj; j++)
          assert(mm(p.L, pack(p.w, V[j], width)).buf ==
                 Mat(T.col(j * width, width)).buf);
      }
      Z.view().plus(T);
    }
    for (int i = 0; i < ni; i++)
      for (int j = 0; j < nj; j++)
        Y.col((start + i * nj + j) * f.h, f.h)
            .assign(Z.col(j * width + i * f.h, f.h));
    start += ni * nj;
    cout << "channel " << k << " " << l << " " << serial(s) << " " << serial(u)
         << " " << start << "/" << w.size() << " " << now() << " " << resident()
         << endl;
  }
  return Y;
}
int rankOf(View M) { return Factor(Mat(M)).r; }
Mat verticalcat(View a, View b) { return tr(hcat(tr(a), tr(b))); }
void test(Part t) {
  auto &p = readplane(t, 2);
  Layout a;
  int rows = 0;
  Mat delta(p.h(), 0);
  for (auto &[k, S] : parents_of(t, 1, 4))
    for (auto &s : S) {
      auto &g = readplane(s, 1);
      auto &e = readplane(s, 0);
      if (e.h()) {
        auto x = unpack(e.w, e.R);
        auto z = Loop(s, k, 1, 0, x).get(t);
        for (auto &v : z)
          delta = hcat(delta, mm(p.L, pack(p.w, v, e.h())));
      }
      for (int i = 0; i < hook(s, t, 1).n(); i++) {
        a[{s, i}] = rows;
        rows += g.n();
      }
    }
  cout << "layout " << rows << " raw " << p.n() << " delta " << delta.n
       << " rank " << rankOf(delta) << endl;
  Projected op(t, p);
  Mat X(p.h(), 0), Y(rows, 0), R(0, 0);
  for (int l : {2, 4, 6})
    for (int k = 2; k <= l; k += 2) {
      set<Part> start;
      for (auto &[n, S] : parents_of(t, 1, l))
        if (n == l)
          for (auto &u : S)
            for (auto &[m, A] : parents_of(u, 1, k))
              if (m == k)
                for (auto &s : A)
                  start.insert(s);
      for (auto &s : start) {
        auto &f = scalar(s, 2);
        if (!f.h)
          continue;
        auto w = listChannels(s, t, k);
        int n = w.size() * f.h;
        auto m = flip(s, t, k, l), z = flip(s, t, l, k);
        assert(mm(z, m).view().isId());
        auto J = kron(m, f.h);
        Mat L = eye(n);
        if (k == l) {
          L.view().plus(J, -1);
          Factor A{Mat(L)};
          L = select_cols(L, A.cols);
        }
        int leading = L.n;
        Mat eval(0, leading);
        if (k + l == 4) {
          auto &h = readplane(s, 0);
          auto A = pack(h.w, f.term[0], f.h);
          assert(mm(h.R, mm(h.L, A)).buf == A.buf);
          Mat W(h.h() * w.size(), n);
          for (int j = 0; j < w.size(); j++)
            W.sub(j * h.h(), j * f.h, h.h(), f.h).assign(mm(h.L, A));
          auto K = Factor(mm(W, L)).kernel();
          L = mm(L, K);
          if (s == D) {
            assert(!h.h() && !A.any());
            assert(hook(D, t, 2).n() == 1);
            auto F = mm(current, coordinates(f.term.at(10), f.h));
            assert(F.any());
            Mat G(w.size(), n);
            for (int j = 0; j < w.size(); j++)
              G.sub(j, j * f.h, 1, f.h).assign(F);
            eval = mm(G, L);
          }
        }
        if (!L.n)
          continue;
        auto M = singlePart(s, t, k, l, f, a);
        auto N = singlePart(s, t, l, k, f, a);
        addmul(M, N, J, -1);
        Mat B = k == l ? direct(s, t, k, l, f)
                       : scale(mm(direct(s, t, l, k, f), J), -1);
        if (k == l) {
          Mat C = B;
          addmul(C, B, J, 1);
          assert(!C.any());
        }
        if (eval.m) {
          assert(!R.m);
          R = Mat(eval.m, X.n);
          R = hcat(R, eval);
        } else
          R = hcat(R, Mat(R.m, L.n));
        X = hcat(X, mm(B, L));
        Y = hcat(Y, mm(M, L));
        cout << "in " << k << " " << l << " " << serial(s) << " " << n << " "
             << leading << " " << L.n << " total " << X.n << " " << now() << " "
             << resident() << endl;
      }
    }
  Mat H(0, X.n);
  for (auto &[key, off] : a) {
    auto &[s, h] = key;
    auto &m = readplane(s, 1);
    auto V = Y.row(off, m.n());
    {
      auto Z = unpack(m.w, V);
      assert(actop(s, Z, 2).empty());
      zeroOperator(actop(s, Z, 0), s);
    }
    H = verticalcat(H, mm(m.L, V));
  }
  auto K = Factor(Mat(H)).kernel();
  assert(H.n == 257 && H.m == 65 && K.n == 192);
  cout << "retained " << K.n << " from " << H.m << " one leg rows and " << H.n
       << " initial columns " << now() << endl;
  X = mm(X, K);
  R = mm(R, K);
  for (auto &[key, off] : a) {
    auto &[s, h] = key;
    auto &m = readplane(s, 1);
    auto V = mm(Y.row(off, m.n()), K);
    if (!V.any())
      continue;
    Section solve;
    solve.read(s, 1);
    auto &e = readplane(s, 0);
    auto A = unpack(e.w, solve(V));
    auto B = actop(s, A, 0);
    polyadd(B, unpack(m.w, V), -1);
    compact(B);
    zeroOperator(B, s);
    int k = degree(t) - degree(s) - 1;
    op.loop(X, s, h, A, -1);
  }
  auto M = X;
  auto Z = hcat(delta, M);
  auto T = verticalcat(Z, hcat(Mat(R.m, delta.n), R));
  assert(delta.n == 4 && rankOf(delta) == 3 && p.h() == 40);
  assert(rankOf(Z) == 40 && rankOf(T) == 42);
  auto A = Factor(Mat(Z)).kernel();
  auto E = mm(hcat(Mat(R.m, delta.n), R), A);
  auto test = Factor(Mat(E));
  assert(test.r == 2);
  test.rows.resize(2);
  auto sample = select_cols(select_rows(E, test.rows), test.cols);
  assert(mm(sample, invert(Mat(sample))).view().isId());
  cout << "two by two";
  for (auto v : sample.buf)
    cout << " " << int(v);
  cout << endl;
  cout << "final " << P << " rows " << Z.m << " cols " << Z.n << " ranks "
       << rankOf(Z) << " " << rankOf(T) << " " << now() << " " << resident()
       << endl;
}
int main(int argc, char **argv) {
  input(argv[1]);
  directory = argv[2];
  readins();
  readloop();
  flowcap = 14;
  D = part("DBBB");
  B = part("BBBBB");
  check(part("DDBB"));
  test(part("FECB"));
}
