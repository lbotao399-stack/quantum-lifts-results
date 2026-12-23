// Express the two prefix orders in the same tests on labelled paths.
#include "hook.hpp"

const Mat &anchored(const Shape &s, int b) {
  static map<Key, Mat> tested;
  auto [it, fresh] = tested.try_emplace({s, b});
  auto &T = it->second;
  if (!fresh)
    return T;
  int n = dim(s, b);
  assert(n);
  if (s.empty())
    return T = eye(n);
  int i = len(s) - 1;
  Shape v = drop(s, i);
  auto f = one(s, b, i);
  map<Pair, Mat> blocks;
  for (auto [a, h, x, k] : index1(v, b).choices) {
    Mat M = mm(anchored(v, a), f->E.row(x, k));
    assert(blocks.emplace(Pair{a, h}, std::move(M)).second);
  }
  T = Mat(n, n);
  mt19937 gen(741);
  for (auto &[pair, M] : blocks) {
    Mat A(n, M.m);
    for (auto &x : A.buf)
      x = int(gen() % 61) - 30;
    T.view().plus(mm(A, M));
  }
  assert(rankOf(T) == n);
  return T;
}

int main(int argc, char **argv) {
  assert(argc == 3);
  start(argv);
  assert(sp);
  auto R = ideal(shape("CBBBB"), 10);
  assert(R.n == 31);
  Mat F(R.n, R.n);
  for (auto &[key, f] : R.places.at(Shape(1, 2))) {
    auto &p = key.first;
    auto &c = key.second;
    assert(f.mix.size() == 1 && f.mix[0].second == 1);
    F.view()
        .sub(f.mix[0].first, f.mix[0].first, f.n, f.n)
        .assign(anchored(p.front(), id.at(c.front())));
  }
  assert(rankOf(F) == R.n);
  ofstream out("projection");
  out << F.m << " " << F.n << "\n";
  for (int i = 0; i < F.m; i++)
    for (int j = 0; j < F.n; j++)
      if (F[i][j])
        out << i << " " << j << " " <<
#ifdef OVER_RATIONALS
            F[i][j]
#else
            int(F[i][j])
#endif
            << "\n";
}
