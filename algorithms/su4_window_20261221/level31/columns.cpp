#include "generated.cpp"
// Construct stable columns by actual finite lifts. Z chooses a scalar cochain.
#include "rank.hpp"
#include <fstream>
#include <iostream>
using namespace std;

static Shape shape(string text) {
  for (auto &c : text) {
    assert('A' <= c && c <= 'Z');
    c -= 64;
  }
  return text;
}

int main(int argc, char **argv) {
  assert(argc == 3 || argc == 4);
  read_tables(argv[1]);
  assert(fold && unitary == 4);
  frame_cap = 256ull << 20;
  ifstream plan(argv[2]);
  string text;
  map<pair<Shape, int>, Matrices> bank;
  int y, h, test, count = 0;
  while (plan >> text >> y >> h >> test) {
    Shape t = shape(text);
    assert(h && y >= 2 && y <= degree(t));
    Paths p(t, y % 2);
    auto space = p.spaces(y);
    int n = size_of(space);
    Mat V(n, h);
    map<tuple<Shape, int, int>, vector<Pair>> columns;
    for (int i = 0; i < h; ++i) {
      string input;
      int m, j, u;
      assert(plan >> input >> m >> j >> u);
      if (input == "Z") {
        assert(y == degree(t) && !m && !j && u >= 0 && u < n);
        V[u][i] = 1;
      } else {
        Shape s = shape(input);
        int k = degree(t) - degree(s);
        assert(k >= 1 && k <= 4 && horizontal(s, t));
        assert(y == m + (k > 1 ? k : 0));
        assert(j >= 0 && j < (k == 1 ? 1 : dim(Shape(1, char(k)), k % 2)));
        columns[{s, m, j}].push_back({u, i});
      }
    }
    for (auto &[a, ids] : columns) {
      auto &[s, m, j] = a;
      Paths q(s, m % 2);
      const Matrices &src = bank.at({s, m});
      Vec select;
      for (auto [u, i] : ids) {
        assert(u >= 0 && u < src.begin()->second.n);
        select.push_back(u);
      }
      Matrices X;
      for (auto &[w, M] : src)
        X[w] = select_cols(M, select);
      auto dest = zeros(space, ids.size());
      multiply(q, p, m, degree(t) - degree(s), j, X, dest);
      auto Z = gather(dest);
      for (int i = 0; i < n; ++i)
        for (int l = 0; l < int(ids.size()); ++l)
          V[i][ids[l].second] = Z[i][l];
    }
    auto [it, fresh] = bank.emplace(make_pair(t, y), scatter(V, space));
    assert(fresh);
    Splits op(p);
    closed(op, it->second, p.spaces(y + 1));
    if (test) {
      ++count;
      Data X;
      X.X = std::move(it->second);
      X.all = X.generated = X.stable = h;
      X.save(p, y);
      it->second = std::move(X.X);
    }
    flush_slots();
  }
  cout << "columns " << bank.size() << " tests " << count << " elapsed "
       << now() << endl;
  assert(plan.eof() && bank.size() == 205 && count == 19);
  bank.clear();
  if (argc == 4)
    return 0;
  result = fopen("certificate", "w");
  assert(result);
  Paths p(shape("FDDA"), 0);
  Splits op(p);
  Filter old;
  frame_cap = 1350ull << 20;
  for (int y = 1; y <= 12; ++y) {
    Filter cur(op, y, old.pivots);
    int h = cur.free.size(), n = size_of(cur.domain);
    assert(h == n - cur.rank - old.rank);
    cout << "length " << P << " " << y << " " << n << " " << old.rank << " "
         << cur.rank << " " << h << " " << now() << " " << resident() << endl;
    if (y == 12) {
      Matrices L = old.left(cur.free), R = cur.right();
      closed(op, L, old.domain, true);
      closed(op, R, cur.image);
      assert(evaluate(L, R).view().isId());
      Generated v(p, y, cur.domain, h, &L, &R, nullptr);
      closed(op, v.data.X, cur.image);
      assert(h == 99 && v.data.stable == 99 && v.data.generated == 99 &&
             old.rank == 64573);
      cout << "FDDA " << P << " 12 H " << h << " S " << v.data.stable << " P "
           << v.data.generated << " previous " << old.rank << " " << now()
           << " " << resident() << endl;
    }
    op.prune(y);
    cur.thin();
    old = std::move(cur);
  }
  assert(!fclose(result));
  return 0;
}
