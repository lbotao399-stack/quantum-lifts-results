#include "fan.hpp"
#include <iostream>
Matrices splitall(Splits &op, const Matrices &in, int y) {
  auto V = zeros(op.paths.spaces(y + 1), 1);
  for (auto &[w, A] : in)
    if (A.any())
      for (auto &t : targets(w))
        if (V.count(t))
          op.apply(w, t, A, V.at(t), false);
  return V;
}

Mat cycles(Paths &s, Splits &L) {
  auto domain = s.spaces(10);
  Mat B = dense(L, s.spaces(9), domain);
  Mat A = dense(L, domain, s.spaces(11));
  assert(A.n == 2877 && B.n == 1546 && A.m == 3068 && !mm(A, B).any());
  int b = Factor(Mat(B)).r;
  assert(b == 1144 && Factor(Mat(A)).r == 1729);
  assert(Factor(dense(L, s.spaces(8), s.spaces(9))).r == 402);
  assert(Factor(dense(L, s.spaces(11), s.spaces(12))).r == 1339);
  int width = 0;
  Mat V;
  for (auto &[w, m] : domain) {
    width += m;
    Mat K = Factor(Mat(A.col(0, width))).kernel();
    Mat D(A.n, K.n);
    D.row(0, width).assign(K);
    Factor F(hcat(B, D));
    cout << "signatures through " << serial(w) << " columns " << width
         << " closed " << D.n << " image " << F.r - b << endl;
    if (!V.n && F.r - b == 4) {
      Vec indices(F.cols.begin() + b, F.cols.end());
      for (auto &j : indices)
        j -= B.n;
      V = select_cols(D, indices);
    }
    if (width == 2565)
      assert(K.n == 916 && F.r == b + 4);
    if (width == 1028)
      assert(K.n == 221 && F.r == b + 1);
  }
  assert(V.n == 4 && Factor(hcat(B, V)).r == 1148 && !mm(A, V).any());
  return V;
}
// The three registered paths and two controls. Use all incoming
// columns and choose both start classes directly from dense kernels.
void channels(const Mat &B, const Mat &V1) {
  for (bool second : {false, true}) {
    auto code = [&](string t) {
      for (char &j : t)
        j -= 64;
      if (second) {
        for (int j = 0; j < 3; j++)
          --t[j];
        t.insert(t.begin() + 3, 2);
      }
      return t;
    };
    // Conditional weights of the horizontal projections, with
    // right lines normalized to one by slots.cpp.
    auto weights = [&](string a, string b, int i, int j, int den, Vec v) {
      Shape x = code(a), z = code(b);
      i += second && i >= 3;
      j += second && j >= 3;
      auto &pieces = strip(x, z, false);
      assert(pieces.size() == v.size());
      for (int k = 0; k < (int)v.size(); k++) {
        Shape u(v.size() - 1, j);
        u.insert(u.begin() + k, char(i));
        auto [p, q] = pieces.at(u);
        assert(q == 1 && mod(den * p - v[k]) == 0);
      }
    };
    weights("DDC", "DDDB", 2, 3, 18, {3, 5, 10});
    weights("DCC", "DDCA", 1, 3, 5, {2, 3});
    weights("DCC", "DDCB", 1, 3, 10, {2, 3, 5});
    Paths start(code("DCC"), 0), end(code("DDDB"), 0);
    int y = 8 - second;

    Splits D(start);
    Mat K = Factor(dense(D, start.spaces(y), start.spaces(y + 1))).kernel();
    auto I = dense(D, start.spaces(y - 1), start.spaces(y));
    auto n = Factor(Mat(I)).r;
    auto base = Factor(hcat(I, K));
    assert(n == (second ? 67 : 103) && base.r == n + 1);
    Mat b(K.col(base.cols.at(n) - I.n, 1));
    closed(D, scatter(b, start.spaces(y)), start.spaces(y + 1));
    Mat V(size_of(end.spaces(y + 2)), 0);
    for (auto path : vector<vector<string>>{{"DCC", "DDC", "DDD", "DDDB"},
                                            {"DCC", "DDC", "DDCA", "DDDB"},
                                            {"DCC", "DDC", "DDCB", "DDDB"},
                                            {"DCC", "DCCA", "DDCA", "DDDB"},
                                            {"DCC", "DCCA", "DDCB", "DDDB"}}) {
      auto x = scatter(b, start.spaces(y));
      int k = y;
      for (int j = 1; j < 4; j++) {
        Paths L(code(path[j - 1]), 0), R(code(path[j]), 0);
        int h = degree(R.t) - degree(L.t);
        assert(h > 0 && h <= 2 && horizontal(L.t, R.t));
        int u = k + (h == 1 ? 0 : h);
        auto z = zeros(R.spaces(u), 1);
        multiply(L, R, k, h, 0, x, z);
        x = std::move(z);
        k = u;
      }
      V = hcat(V, gather(x));
    }
    Splits S(end);
    closed(S, scatter(V, end.spaces(y + 2)), end.spaces(y + 3));

    Mat A =
        second ? dense(S, end.spaces(y + 1), end.spaces(y + 2)) : hcat(B, V1);
    auto Z = tr(Factor(tr(A)).kernel());
    assert(!mm(Z, A).any());
    assert(A.m - Z.m == (second ? 4716 : 7454));
    auto q = mm(Z, V);
    cout << P << " " << serial(end.t) << " incoming " << A.m - Z.m
         << " path rank " << Factor(Mat(q)).r << endl;
    assert(Factor(Mat(q)).r == 2 && Factor(Mat(q.col(0, 2))).r == 2);
    for (int j : {3, 5}) {
      auto v = Factor(Mat(q.col(0, j))).kernel();
      assert(v.n == j - 2 && !mm(q.col(0, j), v).any());
      assert(v[2][0] == 1 && mod(10 * v[0][0] + 3) == 0 &&
             mod(2 * v[1][0] + 3) == 0);
      if (j == 5) {
        assert(v[3][1] == 1 && v[0][1] == 0 && mod(3 * v[1][1] - 2) == 0);
        assert(v[4][2] == 1 && mod(40 * v[0][2] - 3) == 0 &&
               mod(8 * v[1][2] - 3) == 0);
      }
      cout << "kernel " << j << " " << v.n << endl;
      for (int a = 0; a < v.n; a++) {
        for (int i = 0; i < v.m; i++)
          cout << (i ? " " : "") << (int)v[i][a];
        cout << endl;
      }
    }
  }
}
int main(int argc, char **argv) {
  assert(argc == 3 || argc == 4);
  read_tables(argv[1]);
  ifstream files(argv[2]);
  Paths s({5, 5, 5}, 0), t({4, 4, 4, 2}, 0);
  Splits L(s), R(t);
  Fan J(s, t, files);
  auto d = s.spaces(10);
  Mat X = cycles(s, L);
  if (argc == 4) {
    Mat saved(2877, 1);
    ifstream f(argv[3], ios::binary);
    assert(f.read((char *)saved.buf.data(), saved.m) && f.peek() == EOF);
    X = hcat(X, saved);
  }
  for (int y : {9, 10}) {
    auto Z = zeros(s.spaces(y), 1);
    int i = 0;
    for (auto &[w, U] : Z)
      for (auto &x : U.buf) {
        i = mod(47 * i + 13);
        x = centre(i);
      }
    auto M = gather(splitall(R, J.run(Z, y), y));
    assert(M.any());
    M.view().plus(gather(J.run(splitall(L, Z, y), y + 1)));
    assert(!M.any());
    cout << "anticommutator " << y << " ok" << endl;
  }
  Mat V(size_of(t.spaces(10)), X.n);
  for (int c = 0; c < X.n; c++) {
    auto x = scatter(X.col(c, 1), d);
    closed(L, x, s.spaces(11));
    auto v = J.run(x, 10);
    closed(R, v, t.spaces(11));
    auto z = gather(v);
    Mat pieces(z.m, 5), sum(z.m, 1);
    int i = 0;
    for (int ij : {12, 13, 22, 23, 33}) {
      Mat C = gather(J.run(x, 10, ij));
      pieces.col(i++, 1).assign(C);
      sum.view().plus(C);
    }
    assert(z.buf == sum.buf);
    if (c + 1 == X.n && P == 251) {
      Mat leaks(size_of(t.spaces(11)), 5);
      for (int k = 0; k < 5; k++)
        leaks.col(k, 1).assign(
            gather(splitall(R, scatter(pieces.col(k, 1), t.spaces(10)), 10)));
      assert(Factor(Mat(leaks)).r == 3 && !leaks.col(4, 1).any());
      for (int j = 0; j < 4; j++)
        assert(leaks.col(j, 1).any());
      cout << "separate closure defects " << Factor(Mat(leaks)).r << endl;
      for (int k = 0; k < 5; k++)
        cout << k << " " << leaks.col(k, 1).any() << endl;
    }

    cout << "col " << c << " active "
         << count_if(z.buf.begin(), z.buf.end(), [](int x) { return x; })
         << endl;
    V.col(c, 1).assign(z);
  }
  auto B = dense(R, t.spaces(9), t.spaces(10));
  auto Z = tr(Factor(tr(B)).kernel());
  assert(!mm(Z, B).any());
  auto q = mm(Z, V);
  auto A = Factor(Mat(q));
  assert(B.m == 12915 && B.n == 12963 && Z.m == 5462 && A.r == 1);
  assert(Factor(Mat(q.col(0, 4))).r == 1);
  assert(Factor(hcat(B, V)).r == 7454);
  if (argc == 4) {
    cout << "saved column row 132 " << (int)q[132][4] << endl;
    assert(P == 251 && q[132][4] == 42);
  }

  cout << "incoming " << B.m << " " << B.n << " " << B.m - Z.m << " projection "
       << q.m << " " << q.n << " rank " << A.r << endl;
  assert(A.rows[0] == 132 && A.cols[0] == 2 &&
         q[132][2] == (P == 251 ? 115 : 111));
  if (A.r)
    cout << "row " << A.rows[0] << " col " << A.cols[0] << " v "
         << (int)q[A.rows[0]][A.cols[0]] << endl;
  channels(B, V);
}
