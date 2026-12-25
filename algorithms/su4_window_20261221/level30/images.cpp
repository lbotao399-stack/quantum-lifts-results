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
      Mat A = dense(op, p.spaces(y - 1), space);
      const int m = A.n;
      int r = Factor(Mat(A)).r;
      int z = Factor(hcat(A, V)).r;
      cout << P << " " << text << " " << y << " " << n << " " << m << " " << r
           << " " << z << " " << (z - r) << " cpu " << now() << " peak "
           << resident() << endl;
      assert(z == r + h);
    }
    flush_slots();
  }
  assert(plan.eof());
  if (argc == 3) {
    assert(bank.size() == 181 && count == 5);
    return 0;
  }
  assert(bank.size() == 51 && count == 1);
  ifstream cert(argv[3]);
  for (const string &type : {string("BBBBBB"), string("EBBBB")}) {
    string word;
    int d, n;
    assert(cert >> word >> y >> n >> d);
    assert(type == word);
    Shape t = shape(word);
    assert(y == (type == "BBBBBB" ? 9 : 10));
    assert(d == (y == 9 ? 1 : 21));
    Paths p(t, y % 2);
    auto space = p.spaces(y);
    assert(n == size_of(space));
    auto input = [&]() {
      int blocks;
      assert(cert >> blocks);
      auto M = zeros(space, 1);
      assert(int(M.size()) == blocks);
      for (auto &[w, V] : M) {
        int l;
        string label;
        assert(cert >> label >> l);
        assert(l == V.m && (label == "-" ? Shape() : shape(label)) == w);
        for (int j = 0; j < l; j++) {
          int z;
          assert(cert >> z);
          assert(centre(z) == z);
          V[j][0] = z;
        }
      }
      return M;
    };
    auto X = input(), L = input();
    Splits op(p);
    closed(op, X, p.spaces(y + 1));
    closed(op, L, p.spaces(y - 1), true);
    assert(evaluate(L, X).view().isId());
    Mat A = dense(op, p.spaces(y - 1), space);
    Mat U(n, 0);
    if (y == 10) {
      auto &R = bank.at({t, y});
      assert(!evaluate(L, R).any());
      U = gather(R);
    }
    assert(U.n == d - 1);
    auto rank0 = Factor(Mat(A)).r;
    auto rank1 = Factor(hcat(A, U)).r;
    auto rank2 = Factor(hcat(hcat(A, U), gather(X))).r;
    assert(rank0 + d - 1 == rank1 && rank1 + 1 == rank2);
    Mat D = dense(op, space, p.spaces(y + 1));
    int out = Factor(std::move(D)).r;
    assert(out + rank2 == n);
    cout << "generator " << P << " " << word << " " << y << " cochains " << n
         << " incoming " << rank0 << " products " << rank1 << " class " << rank2
         << " outgoing " << out << " pairing 1" << endl;
    flush_slots();
  }
  assert(!(cert >> text) && cert.eof());
}
