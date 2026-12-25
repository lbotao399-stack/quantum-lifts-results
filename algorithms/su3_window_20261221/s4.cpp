// Complete scalar Cartan terms, then generated translation and product columns.
// The chosen target has excess two. Neither operation decreases excess.
#include "../frontier_20261220/rank.hpp"

int main(int argc, char **argv) {
  assert(argc == 2);
  read_tables(argv[1]);
  assert(P == 251 && unitary == 4 && !fold);
  map<pair<Shape, int>, Matrices> basis;
  for (const auto &t : diagrams) {
    int d = degree(t);
    Paths p(t, 0);
    for (int y = max(2, d - 2); y <= min(11, d); ++y) {
      auto space = p.spaces(y);
      int h = size_of(space);
      if (!h)
        continue;
      Mat M(h, 0);
      if (d == y)
        M = eye(h);
      else
        for (auto &[label, R] : basis) {
          auto &[s, m] = label;
          int n = d - degree(s);
          if (n < 1 || n > 4 || m + (n == 1 ? 0 : n) != y || !horizontal(s, t))
            continue;
          int copies = n == 1 ? 1 : dim(Shape(1, char(n)), 0);
          for (int j = 0; j < copies; j++) {
            Paths q(s, 0);
            auto Z = zeros(space, R.begin()->second.n);
            multiply(q, p, m, n, j, R, Z);
            Mat U = hcat(M, gather(Z));
            Factor F{Mat(U)};
            if (F.r > M.n) {
              printf("%s %d via %s %d operation %d copy %d %d -> %d\n",
                     serial(t).c_str(), y, serial(s).c_str(), m, n, j, M.n,
                     F.r);
              M = select_cols(U, F.cols);
            }
          }
        }
      if (M.n)
        basis[{t, y}] = scatter(M, space);
      if (t == Shape({5, 3, 3, 2}) && y == 11) {
        printf("ECCB Y11 Cartan %d generated %d\n", h, M.n);
        assert(h == 10 && M.n == 10);
        return 0;
      }
    }
  }
  return 1;
}
