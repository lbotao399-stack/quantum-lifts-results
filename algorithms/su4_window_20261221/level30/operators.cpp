#include "rank.hpp"
#include <fstream>
#include <iostream>

int main(int argc, char **argv) {
  assert(argc == 4);
  read_tables(argv[1]);
  assert(unitary == 4 && !fold);
  map<pair<Shape, int>, int> need;
  ifstream f(argv[2]);
  ofstream out(argv[3]);
  string tag;
  int y, h;
  while (f >> tag >> y >> h) {
    for (char &c : tag)
      c -= 64;
    need[{tag, y}] = h;
  }
  assert(f.eof() && out);
  int quartic = -1;
  map<pair<Shape, int>, Matrices> history;
  for (const Shape &t : diagrams) {
    int d = degree(t);
    Paths p(t, 0);
    for (int y = 2; y <= d; y++) {
      if (!need.count({t, y}))
        continue;
      int n = need.at({t, y});
      auto space = p.spaces(y);
      int h = size_of(space);
      if (!h) {
        assert(!n);
        continue;
      }
      Mat M(h, 0);
      vector<pair<pair<Shape, int>, Mat>> edges;
      for (auto &[key, a] : history) {
        auto &[s, m] = key;
        int k = d - degree(s);
        if (k < 1 || k > 4 || m + (k == 1 ? 0 : k) != y || !horizontal(s, t))
          continue;
        Paths q(s, 0);
        Matrices Z = zeros(space, a.begin()->second.n);
        assert(k != 4 || quartic >= 0);
        multiply(q, p, m, k, k == 4 ? quartic : 0, a, Z);
        Mat V = gather(Z);
        M = hcat(M, V);
        edges.push_back({key, std::move(V)});
      }
      if (d == y && len(t) == 1 && d <= 4) {
        if (d == 4) {
          assert(h == 2 && Factor(Mat(M)).r == 1);
          quartic = P == 251 ? 0 : 1;
          if (Factor(hcat(M, eye(h).col(quartic, 1))).r != 2)
            quartic = 1 - quartic;
          M = hcat(M, eye(h).col(quartic, 1));
          cout << "quartic slot " << quartic << endl;
        } else {
          assert(h == 1);
          M = eye(1);
        }
      }
      auto F = Factor(Mat(M));
      if (F.r != n)
        cerr << serial(t) << " " << y << " expected " << n << " got " << F.r
             << endl;
      assert(F.r == n);
      if (!n)
        continue;
      Mat B = select_cols(M, F.cols);
      history[{t, y}] = scatter(B, space);
      F.rows.resize(n);
      auto J = invert(select_rows(B, F.rows));
      for (auto &[key, V] : edges) {
        auto &[s, m] = key;
        Mat C = mm(J, select_rows(V, F.rows));
        assert(mm(B, C).buf == V.buf);
        out << serial(s) << " " << m << " " << serial(t) << " " << y << " "
            << C.m << " " << C.n;
        for (int x : C.buf)
          out << " " << x;
        out << "\n";
      }
    }
    flush_slots();
  }
  cout << "nonzero " << history.size() << " total " << need.size() << endl;
}
