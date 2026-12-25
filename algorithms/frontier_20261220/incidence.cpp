// Independent full signed matrices on the possible obstruction targets.
// No representatives, pivot masks or product decisions from the first run.
#include "census.hpp"
static void probe(Shape t, int parity, int y, int r, int h, int s) {
  Paths p(t, parity);
  Splits op(p);
  Dims a = p.spaces(y - 1), b = p.spaces(y), c = p.spaces(y + 1);
  Mat A = dense(op, a, b), B = dense(op, b, c);
  assert(!mm(B, A).any());
  int i = Factor(tr(A)).r, j = Factor(tr(B)).r;
  int n = B.n;
  assert(n - i - j == h && i == r && j == s);
  printf("239 signed %s C=%d Y=%d %d-%d-%d=%d %.3f s %ld bytes\n",
         serial(t).c_str(), sign(parity), y, n, i, j, h, now(), resident());
  fflush(stdout);
  flush_slots();
}
int main(int argc, char **argv) {
  assert(argc == 2);
  read_tables(argv[1]);
  assert(fold && unitary == 3 && P == 239);
  probe(Shape{2, 2, 2, 2, 2, 2}, 1, 7, 206, 0, 185);
  probe(Shape{6, 2, 2, 2, 2}, 0, 10, 4185, 28, 2615);
  probe(Shape{3, 2, 2, 2, 2, 2}, 1, 9, 1371, 0, 598);
  probe(Shape{4, 3, 3, 2, 2}, 1, 10, 11459, 0, 5634);
  probe(Shape{5, 4, 4, 2}, 1, 10, 14226, 1, 13879);
  probe(Shape{7, 3, 3, 2}, 0, 11, 11012, 0, 7899);
}
