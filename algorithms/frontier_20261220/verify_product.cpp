#include "census.hpp"
#include <fstream>
int main(int argc, char **argv) {
  assert(argc == 3);
  read_tables(argv[1]);
  assert(P == 239 && fold && unitary == 3);
  Paths p(Shape{4, 3, 3, 2, 2}, 1);
  auto space = p.spaces(9);
  int n = size_of(space);
  assert(n == 24356);
  Mat products(n, 144);
  int used = 0, extra = 0;
  std::ifstream fin(argv[2]);
  string name;
  int m, g, h;
  while (fin >> name >> m >> g >> h) {
    Shape t = name;
    for (char &i : t)
      i -= 'A' - 1;
    int k = degree(p.t) - degree(t);
    assert(k >= 1 && k <= 3 && horizontal(t, p.t));
    assert(m + (k == 1 ? 0 : k) == 9);
    assert(h == g || (name == "CCBBB" && h == 9 && g == 8));
    int parity = m % 2;
    Paths q(t, parity);
    Matrices X = zeros(q.spaces(m), h);
    string path = "g" + name + "-" + to_string(parity) + "-" + to_string(m);
    FILE *f = fopen(path.c_str(), "rb");
    assert(f);
    for (auto &[w, A] : X)
      assert(fread(A.buf.data(), 1, A.size(), f) == A.size());
    assert(fgetc(f) == EOF && !fclose(f));
    Matrices Y = zeros(space, h);
    multiply(q, p, m, k, 0, X, Y);
    Mat block = gather(Y);
    products.col(used, g).assign(block.col(0, g));
    used += g;
    if (h > g) {
      products.col(143, 1).assign(block.col(g, 1));
      extra++;
    }
  }
  assert(fin.eof() && used == 143 && extra == 1);
  printf("All product columns %d+%d %.3f seconds\n", used, extra, now());
  fflush(stdout);
  Splits op(p);
  Mat A = dense(op, p.spaces(8), space);
  int cols = A.n;
  assert(cols == 20845);
  Mat system = hcat(A, products);
  A.clear();
  Mat B = dense(op, space, p.spaces(10));
  assert(!mm(B, system).any());
  int out = Factor(std::move(B)).r;
  Factor f(std::move(system));
  int inside = 0;
  for (int i : f.cols)
    inside += i < cols;
  assert(inside == 12847 && out == 11459);
  assert(f.r + out == n && f.r - inside == 50 && f.cols.back() == cols + 143);
  printf("239 signed DCCBB C=-1 Y=9 %d-%d-%d=%d, 49 stable and 1 extra proper "
         "column, %.3f seconds %ld bytes\n",
         n, inside, out, f.r - inside, now(), resident());
}
