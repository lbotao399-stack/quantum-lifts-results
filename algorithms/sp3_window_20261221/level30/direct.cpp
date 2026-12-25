#include "rank.hpp"
#include <iostream>
int main(int argc, char **argv) {
  assert(argc == 4);
  read_tables(argv[1]);
  Shape t = argv[2];
  for (auto &c : t)
    c -= 64;
  Paths p(t, 0);
  Splits op(p);
  frame_cap = 480ull << 20;
  int last = atoi(argv[3]);
  Filter old;
  for (int y = 1; y <= last; y++) {
    Filter cur(op, y, old.pivots);
    int n = size_of(cur.domain);
    assert(n == old.rank + cur.rank + cur.free.size());
    cout << "probe " << P << " " << argv[2] << " " << y << " " << n << " "
         << old.rank << " " << cur.rank << " " << cur.free.size() << " "
         << now() << " " << resident() << endl;
    if (y == last) {
      auto L = old.left(cur.free), R = cur.right();
      closed(op, L, old.domain, true);
      closed(op, R, cur.image);
      assert(evaluate(L, R).view().isId());
      cout << "pair " << cur.free.size() << endl;
    }
    op.prune(y);
    cur.thin();
    old = std::move(cur);
  }
}
