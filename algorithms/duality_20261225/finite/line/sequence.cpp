#include "field.hpp"
#include <fstream>
#include <iostream>
#include <map>
#include <string>

Mat read(const string &file) {
  ifstream f(file, ios::binary);
  int m, n;
  f.read((char *)&m, 4);
  f.read((char *)&n, 4);
  assert(f && m > 0 && n > 0);
  Mat t(m, n);
  f.read((char *)t.buf.data(), t.size());
  assert(f && f.peek() == EOF);
  return t;
}
Vec picks(const string &file) {
  ifstream f("pick/" + file);
  Vec u;
  int i;
  while (f >> i)
    u.push_back(i);
  assert(f.eof());
  return u;
}
struct Block {
  string label;
  int copies, n7, n4, i7, i4;
  vector<tuple<string, int, int, int>> terms;
};
struct Level {
  int m = 0, h = 0;
  map<string, Block> blocks;
  void load(ifstream &f) {
    int k;
    assert(f >> k);
    for (int q = 0; q < k; q++) {
      string tag;
      int y, r;
      assert(f >> tag >> y);
      auto &z = blocks[tag];
      z.label = tag + "-" + to_string(y);
      assert(f >> z.copies >> z.n7 >> z.n4 >> r);
      z.i7 = m;
      z.i4 = h;
      m += z.copies * z.n7;
      h += z.copies * z.n4;
      while (r--) {
        string old;
        int u, v, x;
        assert(f >> old >> u >> v >> x);
        z.terms.emplace_back(old, u, v, x);
      }
    }
  }
};
void zero(View X, View Y) {
  auto Z = mm(X, Y);
  assert(!Z.any());
}
int main(int argc, char **argv) {
  assert(argc == 2);
  P = atoi(argv[1]);
  assert(P == 251 || P == 239);
  ifstream f("input");
  const Vec free_dims{113, 1126, 4502, 5998}, plane_dims{113, 1106, 3981, 4120};
  const Vec free_ranks{0, 113, 1013, 3489}, plane_ranks{0, 113, 993, 2988};
  Mat before;
  Level L;
  for (int j = 0; j < 4; j++) {
    Level R;
    R.load(f);
    Mat U(R.m, L.m), D(R.h, L.m);
    for (auto &[name, b] : R.blocks) {
      auto M = read("r7/" + b.label), N = read("r4/" + b.label);
      assert(M.m == b.n7 && N.m == b.n4 && M.n == N.n);
      Vec sel = picks(b.label);
      assert(sel.size() == M.m);
      auto B = select_cols(M, sel), A = select_cols(N, sel);
      assert(Factor(Mat(A)).r == A.m && Factor(Mat(B)).r == B.m);
      if (!j)
        continue;
      map<string, int> offsets;
      int pos = 0;
      ifstream g("source/" + b.label);
      string t;
      int y, l;
      while (g >> t >> y >> l) {
        if (l == 3 || l < 0)
          break;
        if (l == 2)
          offsets[t] = pos;
        pos += picks(t + "-" + to_string(y)).size();
      }
      auto G = invert(Mat(B));
      for (auto &[s, k, i, x] : b.terms) {
        auto &a = L.blocks.at(s);
        assert(0 <= k && k < a.copies && 0 <= i && i < b.copies);
        auto Q = mm(G, M.col(offsets.at(s), a.n7));
        auto H = N.col(offsets.at(s), a.n7);
        auto Z = mm(A, Q);
        Z.view().plus(H, -1);
        assert(!Z.any());
        U.view()
            .sub(b.i7 + i * b.n7, a.i7 + k * a.n7, b.n7, a.n7)
            .plus(Q, centre(x));
        D.view()
            .sub(b.i4 + i * b.n4, a.i7 + k * a.n7, b.n4, a.n7)
            .plus(H, centre(x));
      }
    }
    assert(R.m == free_dims[j] && R.h == plane_dims[j]);
    cout << "space " << R.blocks.size() << " " << R.m << " " << R.h << endl;
    if (j > 1) {
      zero(U, before);
      zero(D, before);
    }
    if (j) {
      int a = Factor(Mat(U)).r, b = Factor(std::move(D)).r;
      assert(a == free_ranks[j] && b == plane_ranks[j]);
      assert(a + free_ranks[j - 1] == L.m && b + plane_ranks[j - 1] == L.h);
      cout << "ranks " << a << " " << b << endl;
      before = std::move(U);
    }
    L = std::move(R);
  }
}
