#include "field.hpp"
// The Python construction supplies a single-pair split matrix and
// rechecks its full product with this deterministic kernel element.
int main(int argc, char **argv) {
  assert(argc == 3);
  int m = atoi(argv[1]), n = atoi(argv[2]);
  assert(n == 9669 && m > 0 && m <= 7401);
  Mat A(m, n);
  assert(fread(A.buf.data(), 1, A.size(), stdin) == A.size() &&
         fgetc(stdin) == EOF);
  Factor F(tr(A));
  Mat seed(n - F.r, 1);
  int j = 17;
  for (auto &x : seed.buf) {
    j = centre(j * 101 + 71);
    x = j;
  }
  Mat x = F.dual(seed, Mat(F.r, 1));
  assert(x.any() && !mm(A, x).any());
  assert(fwrite(x.buf.data(), 1, n, stdout) == size_t(n));
}
