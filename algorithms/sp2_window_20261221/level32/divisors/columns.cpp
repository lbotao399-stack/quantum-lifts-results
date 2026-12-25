// The driver takes the ordered first map and translation from first32.cpp.
#include "maps.hpp"
void release_large_frames();

using Channel = pair<Shape, int>;
map<Channel, Matrices> chosen;
map<Channel, Mat> hits;

void first_images(const char *cas) {
  Paths src(shape("EEE"), 0), a(shape("DDDB"), 0), b(shape("EDDB"), 0);
  auto X = first(src, a, classes(src, 4, 1144, 1729), cas);
  hits[{a.t, 10}] = X;
  hits[{b.t, 10}] = transfer(a, b, X, 10);
}

Mat basis(Paths &p, int y) {
  Splits op(p);
  auto B = dense(op, p.spaces(y - 1), p.spaces(y));
  auto A = dense(op, p.spaces(y), p.spaces(y + 1));
  auto R = Factor(std::move(A)).kernel();
  auto F = Factor(hcat(B, R));
  assert(F.r == 104 && Factor(Mat(B)).r == 103);
  return select_cols(R, Vec{F.cols.at(103) - B.n});
}

int check(Shape s, int y, int rank, int goal, int ceiling) {
  Paths p(s, 0);
  auto space = p.spaces(y);
  int n = size_of(space);
  Mat images(n, 0);
  if (hits.count({s, y}))
    images = hits.at({s, y});
  int hit = images.n ? 1 : 0;
  Mat cols = images;
  if (s == shape("DCC") && y == 8)
    cols = basis(p, y);
  int before = 0;
  for (int k : {1, 2, 4}) {
    if (k == 4)
      before = cols.n;
    for (auto &[key, U] : chosen) {
      auto &[a, m] = key;
      if (degree(a) + k != degree(s) || m + (k == 1 ? 0 : k) != y ||
          !horizontal(a, s))
        continue;
      Paths q(a, 0);
      for (int j = 0; j < (k == 4 ? 2 : 1); j++) {
        auto Z = zeros(space, U.begin()->second.n);
        multiply(q, p, m, k, j, U, Z);
        cols = hcat(cols, gather(Z));
      }
    }
  }
  assert(cols.n > images.n);
  Splits op(p);
  auto all = scatter(cols, space);
  closed(op, all, p.spaces(y + 1));
  Mask old;
  for (int i = 1; i < y; i++) {
    Filter F(op, i, old);
    if (i == y - 1) {
      assert(F.rank == rank);
      // Only the final lower bound is needed. Check every entry of each
      // annihilator against the original split, independently of the seeds.
      auto L = F.left(Labels(12 + goal, Coord{"", -1}));
      closed(op, L, F.domain, true);
      auto proj = evaluate(L, all);
      auto A = Factor(Mat(proj));
      assert(Factor(Mat(proj.col(0, images.n))).r == hit);
      int ordinary = Factor(Mat(proj.col(0, before))).r - hit;
      int gain = A.r - hit;
      cout << P << " " << serial(s) << " " << y << " incoming " << F.rank
           << " hit " << hit << " quadratic " << ordinary << " both " << gain
           << " expected " << goal << " columns " << cols.n << " cpu " << now()
           << " memory " << resident() << endl;
      assert(ordinary == gain && gain == ceiling);
      if (gain) {
        Vec piv(A.cols.begin() + hit, A.cols.end());
        assert(piv.front() >= images.n && piv.back() < before);
        chosen[{s, y}] = scatter(select_cols(cols, piv), space);
      }
      return gain;
    }
    op.prune(i);
    old = std::move(F.pivots);
  }
  abort();
}

int main(int argc, char **argv) {
  assert(argc == 4);
  read_tables(argv[1]);
  frame_cap = 192ull << 20;
  first_images(argv[2]);
  ifstream cases(argv[3]);
  assert(cases);
  string s;
  int y, rank, goal, ceiling, total = 0, exact = 0, predicted = 0;
  while (cases >> s >> y >> rank >> goal >> ceiling) {
    cout << "start " << s << " " << y << endl;
    predicted += goal;
    exact += check(shape(s), y, rank, goal, ceiling);
    total++;
    flush_slots();
    release_large_frames();
  }
  assert(cases.eof() && total == 69 && exact == 149 && predicted == 152);
  cout << "disjoint " << exact << " of " << predicted << " across " << total
       << " types" << endl;
}
