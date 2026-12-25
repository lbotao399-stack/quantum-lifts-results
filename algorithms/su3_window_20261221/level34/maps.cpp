#include "../../frontier_20261220/census.hpp"
#include <fstream>
using Address = pair<Shape, int>;
map<Address, int> dimcart;
Matrices basis(Paths &p, int y) {
  int h = dimcart.at({p.t, y});
  string path = "g" + serial(p.t) + "-0-" + to_string(y);
  FILE *f = fopen(path.c_str(), "rb");
  assert(f);
  auto src = zeros(p.spaces(y), h);
  for (auto &[w, A] : src)
    assert(fread(A.buf.data(), 1, A.size(), f) == A.size());
  assert(fgetc(f) == EOF && !fclose(f));
  return src;
}
int main(int argc, char **argv) {
  assert(argc == 4);
  read_tables(argv[1]);
  assert(P == 251 && !fold && unitary == 3);
  ifstream fin(argv[2]);
  string name;
  int y, n;
  while (fin >> name >> y >> n) {
    for (char &q : name)
      q -= 'A' - 1;
    if (n)
      assert(dimcart.emplace(Address{name, y}, n).second);
  }
  assert(fin.eof());
  FILE *out = fopen(argv[3], "w");
  assert(out);
  int total = 0;
  for (auto &[address, h] : dimcart) {
    auto &[t, y] = address;
    if (y < 2 || y > 9 || degree(t) - y > 7)
      continue;
    Paths p(t, 0);
    auto shape = p.spaces(y);
    Mat R = gather(basis(p, y));
    Factor f{Mat(R)};
    assert(f.r == h);
    f.rows.resize(h);
    Mat z = invert(select_rows(R, f.rows));
    for (auto &[key, g] : dimcart) {
      auto &[u, m] = key;
      int k = degree(t) - degree(u);
      if (k < 1 || k > 3 || m != y - (k == 1 ? 0 : k) || !horizontal(u, t))
        continue;
      Paths q(u, 0);
      auto X = basis(q, m), Y = zeros(shape, g);
      multiply(q, p, m, k, 0, X, Y);
      Mat B = gather(Y);
      Mat M = mm(z, select_rows(B, f.rows));
      assert(mm(R, M).buf == B.buf);
      fprintf(out, "%s %d %s %d %d %d", serial(u).c_str(), m, serial(t).c_str(),
              y, h, g);
      for (int x : M.buf)
        fprintf(out, " %d", x);
      fprintf(out, "\n");
      ++total;
    }
  }
  assert(!fclose(out));
  printf("%d Cartan operator matrices\n", total);
}
