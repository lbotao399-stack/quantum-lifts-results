#include "fan.hpp"
#include <fstream>

// The ordinary packet algorithm includes the full, unfactored path action.
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#define main earlier_driver
#include "../su3_window_20261221/flow.cpp"
#undef main
#pragma GCC diagnostic pop
#include "../su3_window_20261221/level34/augmented.hpp"

static void save(const string &label, View a) {
  ofstream out(label + ".bin", ios::binary);
  assert(out);
  for (int j = 0; j < a.m; j++)
    assert(out.write((const char *)a[j], a.n));
  out.close();
  assert(out);
}

static Mat representatives(Paths &s) {
  Splits op(s);
  const auto c = s.spaces(11);
  Mat B = dense(op, s.spaces(10), c);
  Mat A = dense(op, c, s.spaces(12));
  assert(!mm(A, B).any());
  const int earlier = Factor(dense(op, s.spaces(9), s.spaces(10))).r;
  const int later = Factor(dense(op, s.spaces(12), s.spaces(13))).r;
  const int b = Factor(Mat(B)).r;
  const int a = Factor(Mat(A)).r;
  assert(earlier == 485 && b == 1657 && a == 3126 && later == 3456);
  assert(A.n == 4785 && earlier + b == B.n && a + later == A.m);
  printf("FFF ranks %d %d %d %d, H(11) = %d\n", earlier, b, a, later,
         A.n - a - b);
  // Select cycles modulo the full image. Truncating the trial columns
  // only chooses the witnesses in the finite field. The characteristic
  // zero lifting uses the full A and B.
  int width = 0;
  Mat X;
  Vec gains;
  for (auto &[w, m] : c) {
    width += m;
    Factor f(Mat(A.col(0, width)));
    Mat v = f.kernel(), D(A.n, v.n);
    D.row(0, width).assign(v);
    Factor h(hcat(B, D));
    int gain = h.r - b;
    gains.push_back(gain);
    printf("witness %s %d closed %d gain %d\n", serial(w).c_str(), width, v.n,
           gain);
    if (!X.n && gain == 2) {
      Vec chosen(h.cols.begin() + b, h.cols.end());
      for (int &j : chosen)
        j -= B.n;
      X = select_cols(D, chosen);
      printf("selected %d %d\n", chosen[0], chosen[1]);
    }
  }
  assert(gains == Vec({0, 1, 2, 2}));
  assert(!mm(A, X).any() && Factor(hcat(B, X)).r == b + 2);
  save("source", X);
  return X;
}

static Matrices classical(Splits &op, const Matrices &X, int y) {
  Matrices Z = zeros(op.paths.spaces(y + 1), 1);
  for (auto &[w, A] : X)
    for (auto &u : targets(w))
      if (Z.count(u))
        op.apply(w, u, A, Z.at(u), false);
  return Z;
}

static Matrices images(Paths &s, Paths &v, Mat &X, istream &cas) {
  Fan j(s, v, cas);
  Splits op(s), q(v);
  const auto src = s.spaces(11), target = v.spaces(11);
  Mat out(size_of(target), 2);
  for (int col = 0; col < 2; col++) {
    auto x = scatter(X.col(col, 1), src);
    closed(op, x, s.spaces(12));
    Mat terms(out.m, 5), z(out.m, 1);
    int k = 0;
    for (int ij : {12, 13, 22, 23, 33}) {
      Mat m = gather(j.run(x, 11, ij));
      terms.col(k++, 1).assign(m);
      z.view().plus(m);
      printf("column %d inputs %d nonzero %zu\n", col, ij,
             size_t(count_if(m.buf.begin(), m.buf.end(),
                             [](int t) { return t != 0; })));
    }
    assert(z.any());
    closed(q, scatter(z, target), v.spaces(12));
    save("terms" + to_string(col), terms);
    out.col(col, 1).assign(z);
  }
  save("image", out);
  // These inputs include all allowed numbers of triples. Exercise
  // the relative sign of the two actions on noncycles as well.
  for (int y : {10, 11}) {
    auto T = zeros(s.spaces(y), 1);
    int index = 0;
    for (auto &[w, M] : T)
      for (auto &h : M.buf) {
        index = mod(47 * index + 13);
        h = centre(index);
      }
    auto first = classical(op, T, y);
    auto second = j.run(T, y);
    Mat z = gather(classical(q, second, y));
    assert(z.any());
    z.view().plus(gather(j.run(first, y + 1)));
    assert(!z.any());
    printf("projected anticommutator length %d zero\n", y);
  }
  return scatter(out, target);
}

static void target(const Shape &t, int mode, const Matrices &V) {
  Paths v(t, 1);
  Splits op(v);
  op.bytes = size_t(160) << 20;
  closed(op, V, v.spaces(12));
  Mask rows;
  for (int i = 0; i < 10; i++) {
    Flow f(op, i, rows);
    if (i == 9)
      assert(f.rank == 17333);
    rows = std::move(f.piv);
    op.prune(i + 1);
    op.doubles.clear();
  }
  const auto y = v.spaces(10);
  assert(size_of(y) == 48245 && size_of(v.spaces(11)) == 63895);
  if (mode == 1) {
    // An independent elimination. No sampled rows, streamed panels,
    // or appended columns. Test all original columns on the left.
    Filter F(op, 10, rows);
    F.thin();
    assert(F.rank == 30911 && F.free.size() == 1);
    Labels seeds;
    for (auto &[w, m] : F.image) {
      Vec r = complement(m, F.pivots[w]);
      for (int j = 0; j < 5 && j < int(r.size()); j++)
        seeds.emplace_back(w, r[j * (r.size() - 1) / 4]);
    }
    auto dual = F.left(seeds);
    closed(op, dual, y, true);
    Mat a = evaluate(dual, V);
    assert(Factor(Mat(a)).r == 1);
    for (int j = 0; j < int(seeds.size()); j++) {
      printf("dual %s %d %d %d\n", serial(seeds[j].first).c_str(),
             seeds[j].second, a[j][0], a[j][1]);
    }
    if (P == 251) {
      assert(seeds[2] == Coord(Shape(6, 2), 6992));
      assert(a[2][0] == 1 && a[2][1] == -53);
    }
    save("dual", gather(dual));
    return;
  }
  Flow f(op, 10, rows);
  assert(f.rank == 30911 && f.k == 1);
  int r = augmented(op, 10, rows, V);
  assert(r == 30912);
  op.prune(11);
  op.doubles.clear();
  Flow last(op, 11, f.piv);
  assert(last.rank == 32973 && last.k == 11);
  op.prune(12);
  op.doubles.clear();
  Flow end(op, 12, last.piv);
  assert(end.rank == 22306 && end.k == 0);
  printf("EEEB ranks 17333 %d %d %d, H(10) = %d, H(11) = %d, H(12) = %d, "
         "augmented %d\n",
         f.rank, last.rank, end.rank, f.k, last.k, end.k, r);
}

int main(int argc, char **argv) {
  assert(argc == 3);
  setvbuf(stdout, nullptr, _IOLBF, 0);
  read_tables(argv[1]);
  ifstream file(argv[2]);
  assert(unitary == 3 && fold && cap == 18 && nodes.size() == 40);
  frame_cap = 64ull << 20;
  printf("field %d\n", P);
  Shape t = Shape(3, 5) + char(2);
  Matrices V;
  {
    Paths s(Shape(3, 6), 1), v(t, 1);
    Mat X = representatives(s);
    V = images(s, v, X, file);
    file >> ws;
    assert(file.eof());
  }
  flush_slots();
  target(t, 0, V);
  flush_slots();
  if (P == 251)
    target(t, 1, V);
  printf("passed %d\n", P);
}
