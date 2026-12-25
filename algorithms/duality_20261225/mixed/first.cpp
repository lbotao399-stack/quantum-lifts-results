#include "profiles.hpp"

#include "planes.hpp"

int rankOf(View a) { return Factor(Mat(a)).r; }
Mat act(const Space &a, const Space &b, Mode mode, const Mat &u) {
  assert(u.m == a.n);
  apply_to = &u;
  auto w = action(a, b, mode);
  apply_to = nullptr;
  return w;
}

Mat sources(const Space &a, const Space &b, const Space &c) {
  Vec keep;
  {
    auto S = action(b, c, SPLIT);
    Factor upper(std::move(S));
    keep = upper.free;
    cout << "terminal " << serial(a.t) << " " << c.n << " " << upper.r << " "
         << keep.size() << " cpu " << now() << " rss " << resident() << endl;
  }
  Fold f(a.n, keep, b.n, 64);
  Mat z;
  {
    folding = &f;
    auto M = action(a, b, SPLIT);
    folding = nullptr;
    cout << "folded " << M.m << " " << M.n << " cpu " << now() << " rss "
         << resident() << endl;
    Factor L{std::move(M)};
    cout << "pivots " << L.r << " " << L.free.size() << " cpu " << now()
         << " rss " << resident() << endl;
    Mat seed(L.A.m - L.r, 32);
    mt19937 g(423);
    for (auto &w : seed.buf)
      w = centre(g() % P);
    z = f.expand_rows(L.dual(seed, Mat(L.r, seed.n)));
  }
  assert(!act(a, b, SPLIT, z).any());
  return z;
}

int main(int argc, char **argv) {
  assert(argc == 5);
  P = atoi(argv[2]);
  readin(argv[1]);
  Shape t = shape(argv[3]), v = shape(argv[4]);
  int y = degree(t) - 2;
  Space a(t, y), b(t, y + 1), c(t, y + 2);
  Space d(v, y - 1), e(v, y), f(v, y + 1);
  auto k = sources(a, b, c);
  dump("cycles", k);
  auto z = act(a, e, FIRST, k);
  dump("quantum", z);
  auto U = action(e, f, SPLIT);
  assert(!mm(U, z).any());
  auto R = allsymbols(e);
  assert(!mm(R, z).any());
  int l = rankOf(U);
  Mat w(U.m + R.m, U.n);
  w.row(0, U.m).assign(U);
  w.row(U.m, R.m).assign(R);
  int h = rankOf(w);
  auto T = action(d, e, SPLIT);
  assert(!mm(U, T).any() && !mm(R, T).any());
  int r = rankOf(T), m = Factor(hcat(T, z)).r;
  cout << "ranks " << (sp ? "C" : "B") << " " << P << " " << serial(t) << " "
       << serial(v) << " " << l << " " << h - l << " " << r << " " << m << " "
       << m - r << " left " << e.n - h - m << " cpu " << now() << " rss "
       << resident() << endl;
}
