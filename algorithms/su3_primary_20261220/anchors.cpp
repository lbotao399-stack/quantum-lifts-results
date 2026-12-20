// Descendant-first Cartan evaluations. A route is a sequence of transposed
// diagrams. A step adds a translated slot, a quadratic or a cubic, in order.
#include "rank.hpp"
using Route = vector<Shape>;
struct Family {
  vector<Route> routes;
  Matrices value;
};

int main(int argc, char **argv) {
  assert(argc == 2);
  read_tables(argv[1]);
  assert(!fold && unitary == 3 && P == 251);
  map<Coord, Family> done;
  for (const Shape &t : diagrams) {
    Paths dest(t, 0);
    int d = degree(t);
    for (int y = 2; y <= min(d, 9); ++y) {
      Dims space = dest.spaces(y);
      int n = size_of(space);
      if (!n)
        continue;
      if (y == d && d <= 3) {
        assert(n == 1 && len(t) == 1);
        done[{t, y}] = {{{t}}, scatter(eye(1), space)};
        continue;
      }
      Mat cols(n, 0);
      vector<Route> labels;
      int translations = 0;
      for (int k = 1; k <= 3; ++k) {
        for (auto &[key, family] : done) {
          auto &[s, m] = key;
          if (degree(s) + k != d || m + (k == 1 ? 0 : k) != y ||
              !horizontal(s, t))
            continue;
          Paths source(s, 0);
          auto result = zeros(space, family.routes.size());
          multiply(source, dest, m, k, 0, family.value, result);
          cols = hcat(cols, gather(result));
          for (auto q : family.routes) {
            q.push_back(t);
            labels.push_back(std::move(q));
          }
        }
        if (k == 1)
          translations = cols.n;
      }
      if (!cols.n)
        continue;
      Factor rank{Mat(cols)};
      if (!rank.r)
        continue;
      auto &f = done[{t, y}];
      int low = 0;
      for (int i : rank.cols) {
        low += i < translations;
        f.routes.push_back(labels.at(i));
      }
      Mat A = select_cols(cols, rank.cols);
      rank.rows.resize(rank.r);
      Mat B = invert(select_rows(A, rank.rows));
      // Check that the selected columns really span the previously tested
      // translations and the entire list, in the original rows.
      Mat S = mm(B, select_rows(cols, rank.rows));
      assert(mm(A, S).buf == cols.buf);
      for (int i = low; i < S.m; ++i)
        for (int j = 0; j < translations; ++j)
          assert(!S[i][j]);
      f.value = scatter(A, space);
      if ((serial(t) == "EBBBB" && (y == 7 || y == 9)) ||
          (serial(t) == "FCCB" && y == 9)) {
        printf("%s %d %d %d %d %d\n", serial(t).c_str(), y, n, low, rank.r,
               cols.n);
        for (auto &r : f.routes) {
          for (auto &u : r)
            printf("%s ", serial(u).c_str());
          printf("\n");
        }
      }
    }
    flush_slots();
  }
}
