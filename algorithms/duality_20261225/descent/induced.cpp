// The first physical arrow on the orthogonal quotient and the simultaneous
// map to the next smaller quotient in the same basis.
#include "maps.hpp"

int actual_dimension;
using Frame = map<int, vector<Shape>>;
Frame retained;
void threshold(int r) {
  last = retained;
  for (auto &[y, v] : last)
    erase_if(v, [r](auto &s) { return s[0] < 2 * r + 2; });
}

// All nested spaces use the same prefix tableaux. Embed by the actual
// positions of the endpoint shapes, without a coordinate change.
Vec embed(const Space &a, const Space &b) {
  assert(a.t == b.t && a.y == b.y);
  Vec x(a.n, -1);
  for (auto &[w, terms] : a.places)
    for (auto &[key, f] : terms) {
      auto &u = b.places.at(w).at(key);
      assert(f.n == u.n && f.mix.size() == u.mix.size());
      for (int j = 0; j < int(f.mix.size()); j++) {
        auto [i, m] = f.mix[j];
        auto [h, n] = u.mix[j];
        assert(m == n);
        for (int k = 0; k < f.n; k++) {
          if (x[i + k] < 0)
            x[i + k] = h + k;
          assert(x[i + k] == h + k);
        }
      }
    }
  assert(set<int>(x.begin(), x.end()).size() == x.size());
  assert(*min_element(x.begin(), x.end()) >= 0);
  return x;
}

Mat lift(View v, const Space &a, const Space &b) {
  auto indices = embed(a, b);
  Mat w(b.n, v.n);
  for (int i = 0; i < a.n; i++)
    w.row(indices[i], 1).assign(v.row(i, 1));
  return w;
}

Mat solve_into(const Mat &d, const Mat &b) {
  Factor f{tr(d)};
  auto z = f.dual(Mat(d.n - f.r, b.n), select_rows(b, f.cols));
  cout << "solve " << d.m << " " << d.n << " " << f.r << " " << b.n << endl;
  assert(mm(d, z).buf == b.buf);
  return z;
}
int rk(const Mat &v) { return Factor(Mat(v)).r; }
Mat complement(const Mat &incoming, const Mat &outgoing) {
  Mat kernel = Factor(Mat(outgoing)).kernel();
  Factor f{hcat(incoming, kernel)};
  Vec cols;
  for (int j : f.cols)
    if (j >= incoming.n)
      cols.push_back(j - incoming.n);
  auto z = select_cols(kernel, cols);
  assert(rk(incoming) + rk(outgoing) + z.n == outgoing.n);
  return z;
}

int main(int argc, char **argv) {
  assert(argc == 6);
  P = atoi(argv[2]);
  int r = atoi(argv[3]);
  actual_dimension = 2 * r + 1;
  readin(argv[1]);
  assert(!sp);
  retained = last;
  Shape t = shape(argv[4]), z = shape(argv[5]), s = t;
  s[0] -= 2;
  int y = degree(t) - 2;
  assert(y == 2 * r + 4 && degree(z) == y + 1);
  threshold(r);
  Space a(t, y), b(t, y + 1), c(t, y + 2);
  Space u(z, y), v(z, y + 1);
  threshold(r - 1);
  Space A(s, y - 2), B(s, y - 1);
  Space aa(t, y), bb(t, y + 1);
  threshold(r - 2);
  Space uu(z, y), vv(z, y + 1);
  Mat incoming = action(a, b, SPLIT), outgoing = action(b, c, SPLIT);
  Mat lower = action(A, B, SPLIT), D = remove_pair(b, B);
  Mat W = complement(incoming, outgoing);
  auto Wlow = mm(D, W);
  cout << "outside " << W.n << " lower " << rk(lower) << " with restriction "
       << rk(hcat(lower, Wlow)) << endl;

  // Seek a preimage in a smaller frame than the whole universal space.
  // Only the displayed solves are required in this frame. Lifting uses
  // the universal complex, acyclic at the odd length over both fields.
  Mat K;
  {
    auto q = action(aa, bb, SPLIT);
    K = solve_into(q, lift(W, b, bb));
  }
  auto Q = action(u, v, SPLIT);
  auto I = mm(action(b, v, FIRST), W);
  auto V = solve_into(Q, I);
  auto Z = mm(action(aa, uu, FIRST), K);
  auto S = action(uu, vv, SPLIT);
  auto test = mm(S, Z);
  auto ref = lift(I, v, vv);
  test.view().plus(ref);
  cout << "anticommutator " << rk(test) << endl;
  assert(!test.any());
  Z.view().plus(lift(V, u, uu));
  assert(!mm(S, Z).any());

  auto rows = symbols(uu, y - 2);
  Mat relations = mm(rows, lift(Factor(Mat(Q)).kernel(), u, uu));
  Mat measured = mm(rows, Z);
  Mat annihilator = tr(Factor(tr(relations)).kernel());
  auto first = mm(annihilator, measured);
  Mat source = Factor(Mat(first)).kernel();
  auto restricted = mm(Wlow, source);
  int rank = rk(first);
  int gain = rk(hcat(lower, restricted)) - rk(lower);
  cout << "result " << P << " " << r << " " << W.n << " " << rows.m << " "
       << rk(relations) << " " << rank << " " << source.n << " " << gain
       << endl;
  assert(rank == W.n - 1 && source.n == 1 && gain == 1);
  dump("W", W);
  dump("K", K);
  dump("V", V);
  dump("measured", measured);
  dump("restricted", restricted);
  dump("relations", relations);
}
