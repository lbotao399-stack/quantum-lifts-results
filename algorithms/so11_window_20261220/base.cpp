#include "frame.hpp"
#include "disk.hpp"
Vec indices(const Words &small, const Words &raw) {
  Vec v(dim(small));
  for (auto &[w, x] : small) {
    auto &y = raw.at(w);
    assert(x.n == y.n);
    for (int i = 0; i < x.n; i++)
      v[x.x + i] = y.x + i;
  }
  return v;
}
void framepart(const Frame &a, const Words &raw, const Vec &pick,
               vector<Piece> &out, bool up) {
  int used = 0;
  for (auto &[q, x] : a.g) {
    auto &b = a.f.at(q);
    Vec u, v;
    int h = b.free.size();
    for (int i = 0; i < int(pick.size()); i++) {
      int j = pick[i] - b.offset;
      if (0 <= j && j < h) {
        u.push_back(i);
        v.push_back(j);
      }
    }
    if (!u.size())
      continue;
    auto w = indices(x, raw);
    bool ident = a.p == 0;
    used += u.size();
    out.push_back(
        {std::move(u), ident ? v : std::move(w),
         ident ? Mat() : (up ? select_cols(b.E, v) : select_rows(b.D, v))});
    if (ident)
      for (auto &j : out.back().raw)
        j = w[j];
  }
  assert(used == int(pick.size()));
}
void lift(const Frame &a, const Part &t, View R, View L) {
  Plane X;
  X.w = flatten(a.g);
  int n = dim(X.w);
  X.R = Mat(n, R.n);
  X.L = Mat(R.n, n);
  assert(R.m == a.h && L.m == R.n && L.n == R.m);
  if (R.n) {
    for (auto &[q, x] : a.g) {
      auto &b = a.f.at(q);
      int h = b.free.size();
      if (!h)
        continue;
      Vec ix = indices(x, X.w);
      auto r = R.row(b.offset, h), l = L.col(b.offset, h);
      if (a.p == 0) {
        placeRows(X.R, ix, r);
        placeCols(X.L, ix, l);
      } else {
        auto v = mm(b.E, r), u = mm(l, b.D);
        placeRows(X.R, ix, v);
        placeCols(X.L, ix, u);
      }
    }
    assert(mm(X.L, X.R).view().isId());
  }
  X.save(t, a.p);
}
void solvebase(State t) {
  int k = degree(t.s) - 12;
  double start = now();
  Frame a(t, 0);
  Factor prev(Mat(a.h, 0));
  Mat old(a.h, 0);
  Vec e;
  for (int p = 0; p <= k; p++) {
    double q = now();
    Frame b(t, p + 1);
    double r = now();
    Mat A = d(a, b);
    double s = now();
    assert(A.n == old.m);
    if (old.n)
      assert(!mm(A, old).any());
    Vec take(prev.rows.begin() + prev.r, prev.rows.end());
    Factor cur{select_cols(A, take)};
    if (P == 239) {
      // Independent rank with the entire incoming image left in place.
      assert(Factor(tr(A)).r == cur.r);
    }
    int h = a.h - prev.r - cur.r;
    assert(h >= 0);
    Mat R(a.h, h);
    placeRows(R, take, cur.kernel());
    Mat seed(int(take.size()), h);
    for (int i = 0; i < h; i++)
      seed[cur.free[i]][i] = 1;
    Mat L = tr(prev.dual(seed, Mat(prev.r, h)));
    assert(!mm(L, old).any() && !mm(A, R).any() && mm(L, R).view().isId());
    old.clear();
    prev.A.clear();
    lift(a, t.s, R, L);
    e.push_back(a.h);
    e.push_back(cur.r);
    e.push_back(h);
    double w = now();
    if (p < k && (p > 0 || degree(t.s) <= 16) && !getenv("NOSECTION")) {
      Section z;
      auto src = flatten(a.g), dst = flatten(b.g);
      z.n = dim(src);
      z.m = dim(dst);
      Vec rows(cur.rows.begin(), cur.rows.begin() + cur.r), cols;
      for (auto i : cur.cols)
        cols.push_back(take[i]);
      framepart(a, src, cols, z.e, true);
      framepart(b, dst, rows, z.d, false);
      auto pivot = select_cols(select_rows(A, rows), cols);
      if (cur.r)
        z.U = invert(Mat(pivot));
      if (verify)
        assert(mm(pivot, z.U).view().isId());
      z.save(t.s, p + 1);
    }
    if (detail)
      printf("stage %s p%d %d -> %d rank %d left %d times %.3f %.3f %.3f %.3f "
             "rss %ld\n",
             serial(t.s).c_str(), p, a.h, b.h, cur.r, h, r - q, s - r, w - s,
             now() - w, resident());
    fflush(stdout);
    prev = std::move(cur);
    a = std::move(b);
    old = std::move(A);
  }
  printf("e2 %s", serial(t.s).c_str());
  for (int z : e)
    printf(" %d", z);
  printf(" cpu %.3f total %.3f rss %ld basis %.1f tool %.1f sym %.3f\n",
         now() - start, now(), resident(), basisBytes / 1e6, toolBytes / 1e6,
         makeSeconds);
  clear_frames();
}
int main(int argc, char **argv) {
  assert(argc >= 3);
  input(argv[1]);
  directory = argv[2];
  filesystem::create_directories(directory);
  detail = getenv("DETAIL");
  verify = getenv("VERIFY");
  setvbuf(stdout, nullptr, _IOLBF, 0);
  for (int i = 3; i < argc; i++)
    solvebase({part(argv[i]), 0});
}
