#include "census.hpp"
#include <fstream>
#include <iostream>
using Address = pair<Shape, int>;
map<Address, int> dims;
Matrices saved(Paths &p, int y, string dir) {
  int h = dims.at({p.t, y});
  auto src = zeros(p.spaces(y), h);
  string name = dir + "/g" + serial(p.t) + "-0-" + to_string(y);
  FILE *f = fopen(name.c_str(), "rb");
  assert(f);
  for (auto &[w, M] : src)
    assert(fread(M.buf.data(), 1, M.size(), f) == M.size());
  assert(fgetc(f) == EOF && !fclose(f));
  return src;
}
int main(int argc, char **argv) {
  assert(argc == 5);
  read_tables(argv[1]);
  string dir = argv[2];
  ifstream input(argv[3]);
  string tag;
  int y, n;
  while (input >> tag >> y >> n) {
    for (char &c : tag)
      c -= 64;
    if (n)
      dims[{tag, y}] = n;
  }
  assert(input.eof());
  FILE *file = fopen(argv[4], "w");
  assert(file);
  for (auto &[key, h] : dims) {
    auto &[t, y] = key;
    Paths p(t, 0);
    auto c = p.spaces(y);
    vector<Address> parents;
    for (auto &[q, g] : dims) {
      auto &[s, k] = q;
      int m = degree(t) - degree(s);
      if (m < 1 || m > 2 || k != y - (m == 2 ? 2 : 0) || !horizontal(s, t))
        continue;
      parents.push_back(q);
    }
    if (parents.empty())
      continue;
    Splits op(p);
    Mat R = gather(saved(p, y, dir));
    Mat B = dense(op, p.spaces(y - 1), c);
    Factor F(hcat(B, R));
    int b = F.r - h;
    for (int i = 0; i < h; i++)
      assert(F.cols[b + i] == B.n + i);
    Mat V(F.r, h);
    for (int i = 0; i < h; i++)
      V[b + i][i] = 1;
    Mat L = tr(F.dual(Mat(B.m - F.r, h), V));
    assert(!mm(L, B).any() && mm(L, R).view().isId());
    Mat Z(h, 0);
    for (auto &[u, m] : parents) {
      int k = degree(t) - degree(u);
      Paths q(u, 0);
      auto X = saved(q, m, dir);
      auto Y = zeros(c, dims.at({u, m}));
      multiply(q, p, m, k, 0, X, Y);
      closed(op, Y, p.spaces(y + 1));
      Mat A = mm(L, gather(Y));
      fprintf(file, "%s %d %s %d %d %d", serial(u).c_str(), m,
              serial(t).c_str(), y, h, A.n);
      for (int x : A.buf)
        fprintf(file, " %d", x);
      fprintf(file, "\n");
      Z = hcat(Z, A);
    }
    int got = Factor(Mat(Z)).r;
    if (serial(t) == "EBBBB" && y == 10) {
      assert(b == 3656 && h == 6 && Z.n == 20 && got == 5);
      cout << serial(t) << " length " << y << " incoming " << b << " classes "
           << h << " routes " << Z.n << " rank " << got << endl;
    }
  }
  assert(!fclose(file));
}
