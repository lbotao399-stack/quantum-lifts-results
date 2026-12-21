// Expand translations and even multipliers on the three independent planes.
#include <iostream>
#include "rank.hpp"
int main(int argc, char **argv) {
  assert(argc == 2);
  read_tables(argv[1]);
  assert((P == 251 || P == 239) && unitary == 4 && !fold);
  map<pair<Shape, int>, Matrices> basis;
  for (const auto &t : diagrams) {
    int d = degree(t);
    Paths p(t, 0);
    for (int y = 2; y <= d; y += 2) {
      auto space = p.spaces(y);
      int h = size_of(space);
      if (!h)
        continue;
      Mat M(h, 0);
      if (y == d && (P == 239 || (len(t) == 1 && d <= 6)))
        M = eye(h);
      else {
        vector<tuple<Shape, int, int, int>> inputs;
        for (auto &[key, R] : basis) {
          auto &[s, m] = key;
          int n = d - degree(s);
          if (n < 1 || n > 6 || (n != 1 && n % 2) ||
              m + (n == 1 ? 0 : n) != y || !horizontal(s, t))
            continue;
          int copies = n == 1 ? 1 : dim(Shape(1, char(n)), 0);
          for (int j = 0; j < copies; ++j)
            inputs.emplace_back(s, m, n, j);
        }
        if (P == 239)
          reverse(inputs.begin(), inputs.end());
        for (auto &[s, m, n, j] : inputs) {
          auto &R = basis.at({s, m});
          Paths q(s, 0);
          auto Z = zeros(space, R.begin()->second.n);
          multiply(q, p, m, n, j, R, Z);
          Mat U = hcat(M, gather(Z));
          Factor F{Mat(U)};
          M = select_cols(U, F.cols);
          if (M.n == h)
            break;
        }
      }
      if (M.n)
        basis[{t, y}] = scatter(M, space);
      cout << serial(t) << " " << y << " " << h << " " << M.n << "\n";
    }
    flush_slots();
  }
}
