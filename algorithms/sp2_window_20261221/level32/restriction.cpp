#include "rank.hpp"
#include <fstream>
#include <iostream>
Shape shape(string s) {
  for (auto &c : s)
    c -= 64;
  return s;
}
// Test a colour projection by the entire annihilator of the scalar commutator
// ideal.
static map<Shape, Mat> rows;
static const Mat &quotient(const Shape &t) {
  auto [it, first] = rows.try_emplace(t);
  if (first) {
    Paths p(t, 0);
    Splits op(p);
    int k = degree(t);
    auto B = dense(op, p.spaces(k - 1), p.spaces(k));
    it->second = tr(Factor(tr(B)).kernel());
    cout << "scalar " << serial(t) << " " << B.m << " " << it->second.m << endl;
    assert(!mm(it->second, B).any());
  }
  return it->second;
}
struct Cartan {
  Paths &p;
  int columns;
  vector<Mat> probes;
  using States = map<int, vector<Mat>>;
  void expand(const Shape &s, const Shape &u, const Shape &w, const States &X) {
    if (w.empty()) {
      assert(s == p.t && X.size() == 1 && X.count(0));
      auto &Q = quotient(u);
      if (!Q.m)
        return;
      Mat M(dim(u, 0), columns);
      for (int j = 0; j < columns; j++)
        M.col(j, 1).assign(X.at(0)[j]);
      auto Y = mm(Q, M);
      if (Y.any())
        probes.push_back(std::move(Y));
      return;
    }
    auto rem = w.substr(1);
    // Keep the Taylor strip and colour box histories distinct. The intermediate
    // irreducible and the edge index are summed before reading any coordinates.
    map<pair<Shape, Shape>, States> next;
    for (auto &[a, col] : X) {
      for (auto &[edge, F] : p.pull(s, a, w, w[0])) {
        auto &[r, b, h] = edge;
        for (int k = 0; k < 2; k++) {
          if (k && width(u, 0) == width(u, 1))
            continue;
          Shape v = u;
          if (k == len(v))
            v += char(1);
          else
            v[k]++;
          if (!dim(v, b))
            continue;
          auto &target = next[{r, v}][b];
          if (target.empty())
            target.assign(columns, Mat(dim(v, b), F.E.m));
          int start = index1(u, b).find(a, h);
          assert(start >= 0);
          auto frame = one(v, b, k);
          auto D = frame->D.col(start, dim(u, a));
          for (int j = 0; j < columns; j++) {
            if (col[j].any())
              addmul(target[j], D, mm(col[j], tr(F.E)));
          }
        }
      }
    }
    for (auto &[key, col] : next)
      expand(key.first, key.second, rem, col);
  }
  Mat act(const Matrices &x) {
    // For the single slots use one fixed tableau in each prefix. More than two
    // rows restrict to zero on the two-dimensional Cartan.
    for (auto &[w, M] : x) {
      map<Shape, States> start;
      for (auto &[key, z] : p.layout(w).entry) {
        auto &[s, a] = key;
        if (len(s) > 2)
          continue;
        assert(M.n == columns);
        auto &cols = start[s][a];
        for (int j = 0; j < columns; j++) {
          Mat flat(M.sub(z.x, j, z.size(), 1));
          flat.m = z.n;
          flat.n = z.h;
          cols.push_back(std::move(flat));
        }
      }
      for (auto &[s, cols] : start)
        expand(s, s, w, cols);
    }
    int m = 0;
    for (auto &A : probes)
      m += A.m;
    Mat T(m, columns);
    int i = 0;
    for (auto &A : probes) {
      T.row(i, A.m).assign(A);
      i += A.m;
    }
    return T;
  }
};
int main(int argc, char **argv) {
  assert(argc == 2);
  read_tables(argv[1]);
  // Class counts are checked against the generated frame by the driver.
  for (auto [name, y, h, b, expected] :
       vector<tuple<string, int, int, int, int>>{{"ECBBB", 10, 38, 36, 38},
                                                 {"CBBBB", 8, 2, 1, 2},
                                                 {"CCCAA", 8, 3, 2, 3},
                                                 {"DCC", 8, 1, 1, 0},
                                                 {"DCCBB", 10, 10, 9, 10}}) {
    Paths p(shape(name), 0);
    Splits op(p);
    auto X = zeros(p.spaces(y), h);
    ifstream f("g" + name + "-0-" + to_string(y), ios::binary);
    assert(f);
    for (auto &[w, A] : X)
      assert(f.read((char *)A.buf.data(), A.size()));
    assert(f.peek() == EOF);
    closed(op, X, p.spaces(y + 1));
    Cartan C{p, h, {}};
    auto M = C.act(X);
    auto F = Factor(Mat(M));
    int stable = Factor(Mat(M.col(0, b))).r;
    int first = Factor(Mat(M.col(0, min(h, b + 1)))).r;
    assert(F.r == expected && stable == min(expected, b) &&
           first == min(expected, b + 1));
    cout << name << " " << y << " " << M.m << " x " << M.n << " stable "
         << stable << " one more " << first << " all " << F.r << endl;
    if (F.r) {
      cout << "pivot rows";
      for (int j = 0; j < F.r; j++)
        cout << " " << F.rows[j];
      cout << endl;
      auto minor = select_rows(M, Vec(F.rows.begin(), F.rows.begin() + F.r));
      assert(minor.m == minor.n && mm(minor, invert(Mat(minor))).view().isId());
    }
    flush_slots();
  }
}
