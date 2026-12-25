// Solve the Wick normal equations by a full rank-revealing factorization.
#include "solve.cpp"

int main(int argc, char **argv) {
  assert(argc == 3 && P == 251);
  constexpr int n = 21455;
  Mat M(n, n), r(n, 1);
  FILE *in = fopen(argv[1], "rb");
  assert(in);
  for (int i = 0; i < n; i++) {
    assert(fread(M[i], 1, n, in) == n);
    assert(fread(r[i], 1, 1, in) == 1);
  }
  Mat tail(1, n + 1);
  assert(fread(tail[0], 1, n + 1, in) == n + 1);
  assert(getc(in) == EOF && fclose(in) == 0);
  for (int i = 0; i < n; i++)
    assert(r[i][0] == tail[0][i]);
  Factor F(std::move(M));
  printf("normal rank %d dimension %d\n", F.r, n);
  fflush(stdout);
  assert(F.r == 21437);
  auto [X, W] = project_rhs(F, r);
  assert(!W.view().any());
  Mat u(n, 1);
  int g = tail[0][n];
  for (int i = 0; i < F.r; i++) {
    u[F.cols[i]][0] = X[i][0];
    g = centre(g - X[i][0] * r[F.cols[i]][0]);
  }
  printf("residual norm in the tableau frame %d\n", (g + P) % P);
  assert((g + P) % P == 134);
  FILE *out = fopen(argv[2], "wb");
  assert(out && fwrite(u[0], 1, n, out) == n && !fclose(out));
}
