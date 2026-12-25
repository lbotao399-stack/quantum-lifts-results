#include "moment.cpp"
#include "rank.hpp"
#include <iostream>
using Target = pair<Shape, int>;
struct Source {
  Target key;
  int h;
};
struct Record {
  int n;
  Matrices x;
};
map<int, Mat> gen;
map<Target, Record> history;
void writefile(const string &key, const Mat &X) {
  auto f = fopen(key.c_str(), "wb");
  assert(f);
  for (int n : {X.m, X.n})
    assert(fwrite(&n, 4, 1, f) == 1);
  assert(fwrite(X.buf.data(), 1, X.size(), f) == X.size());
  assert(!fclose(f));
}
void compute(Shape t, int y) {
  int d = degree(t);
  Paths p(t, 0);
  auto space = p.spaces(y);
  int n = size_of(space);
  Mat M(n, 0);
  string label = serial(t) + "-" + to_string(y);
  vector<Source> sources;
  for (auto &[key, v] : history) {
    auto &[s, k] = key;
    int h = d - degree(s);
    if (!h || (h != 1 && h % 2) || k + (h == 1 ? 0 : h) != y ||
        !horizontal(s, t))
      continue;
    Mat Q(n, v.n);
    if (n && !v.x.empty()) {
      auto Z = zeros(space, v.n);
      Paths q(s, 0);
      if (h == 1) {
        multiply(q, p, k, h, 0, v.x, Z);
        Q = gather(Z);
      } else
        for (int i = 0; i < gen.at(h).m; i++)
          if (gen.at(h)[i][0]) {
            Z = zeros(space, v.n);
            multiply(q, p, k, h, i, v.x, Z);
            Q.view().plus(gather(Z), gen.at(h)[i][0]);
          }
    }
    sources.push_back({key, h});
    M = hcat(M, Q);
  }
  if (len(t) == 1 && d == y) {
    auto a = scalar(d);
    gen[y] = a;
    M = hcat(M, a);
  }
  if (!M.n)
    return;
  // Choose input recipes using only scalar products and translations.
  const int width = M.n;
  if (y == 14 && d == 16) {
    for (int op : {3, -1})
      for (auto &[key, v] : history) {
        auto &[s, k] = key;
        if (k != 12)
          continue;
        if (op == 3 && (degree(s) != 13 || !horizontal(s, t)))
          continue;
        if (op < 0 && (serial(s) != "HDAA" || serial(t) != "GECA"))
          continue;
        auto Z = zeros(space, v.n);
        Paths q(s, 0);
        if (op == 3)
          vary(q, p, v.x, Z);
        else
          moment(q, p, Shape{7, 4, 1, 1}, v.x, Z);
        sources.push_back({key, op});
        M = hcat(M, gather(Z));
      }
  }
  auto z = Factor(Mat(M));
  for (int j : z.cols)
    assert(j < width);
  Vec piv;
  if (unitary == 7) {
    auto f = fopen(("../pick/" + label).c_str(), "w");
    assert(f);
    for (auto j : z.cols)
      fprintf(f, "%d ", j);
    fclose(f);
    piv = z.cols;
    auto g = fopen(("../source/" + label).c_str(), "w");
    assert(g);
    for (auto &q : sources)
      fprintf(g, "%s %d %d\n", serial(q.key.first).c_str(), q.key.second, q.h);
    fclose(g);
  } else {
    auto f = fopen(("../pick/" + label).c_str(), "r");
    assert(f);
    int j;
    while (fscanf(f, "%d", &j) == 1)
      piv.push_back(j);
    fclose(f);
  }
  auto v = select_cols(M, piv);
  if (unitary != 7)
    assert(Factor(Mat(v)).r == z.r);
  if (piv.size())
    history[{t, y}] = {int(piv.size()), scatter(v, space)};
  Vec r(z.rows.begin(), z.rows.begin() + z.r);
  writefile(label, select_rows(M, r));
  cout << serial(t) << " " << y << " " << M.m << " " << M.n << " " << z.r << " "
       << now() << " " << resident() << endl;
}
int main(int argc, char **argv) {
  read_tables(argv[1]);
  setup();
  for (auto &t : diagrams) {
    int n = degree(t);
    for (int y = 2; y <= n && y <= 14; y += 2)
      if (n - y <= 2)
        compute(t, y);
    flush_slots();
  }
}
