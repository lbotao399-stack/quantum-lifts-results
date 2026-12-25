// Stable restrictions vanish on every transgression into the two-pair part.
#include "ordinary.hpp"
struct Block {
  Part s;
  int j;
  int n;
  int x;
};
int rankof(View v) { return Factor(Mat(v)).r; }
vector<Block> read(const Part &u) {
  File f("trial" + serial(u), false);
  assert(f.integer() == P);
  vector<Block> v;
  int x = 0;
  while (f.integer()) {
    auto s = f.shape();
    int j = f.integer();
    auto lift = f.matrix();
    v.push_back({s, j, lift.n, x});
    x += lift.n;
  }
  return v;
}
using Offsets = map<pair<Part, Part>, int>;
Mat mat(const Part &u) {
  File f("bar" + serial(u), false);
  assert(f.integer() == P);
  return f.matrix();
}
Mat constraints(const Offsets &offset, int n) {
  vector<Mat> W;
  for (string key : {"FDD", "EDDA", "EDCB", "FDBB"}) {
    auto u = part(key);
    auto v = read(u);
    auto E = mat(u);
    set<Part> sub;
    for (auto &[pos, _] : offset)
      sub.insert(pos.second);
    for (auto &w : sub) {
      if (!inside(w, u) || !vertical(w, u))
        continue;
      Mat J(E.m, n);
      for (auto &a : v) {
        if (!offset.count({a.s, w}))
          continue;
        auto &g = hook(a.s, u, 1);
        for (int h = 0; h < int(g.u.size()); h++) {
          if (g.u[h] != w)
            continue;
          auto M = J.col(offset.at({a.s, w}), a.n);
          int k = degree(w) - degree(a.s) + 1;
          M.plus(E.col(a.x, a.n), k * g.D[a.j][h]);
        }
      }
      if (J.any())
        W.push_back(std::move(J));
    }
  }
  return rowstack(W, n);
}
