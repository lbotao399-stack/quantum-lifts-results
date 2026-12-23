#include "fan.hpp"
#include <fstream>

// The ordinary packet algorithm includes the full, unfactored path action.
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#define main earlier_driver
#include "../su3_window_20261221/flow.cpp"
#undef main
#pragma GCC diagnostic pop

static void save(const string &label, View a) {
  ofstream out(label + ".bin", ios::binary);
  assert(out);
  for (int j = 0; j < a.m; j++)
    assert(out.write((const char *)a[j], a.n));
  out.close();
  assert(out);
}

static Matrices classical(Splits &op, const Matrices &X, int y) {
  Matrices Z = zeros(op.paths.spaces(y + 1), 1);
  for (auto &[w, A] : X)
    for (auto &u : targets(w))
      if (Z.count(u))
        op.apply(w, u, A, Z.at(u), false);
  return Z;
}

#include "dotted.hpp"
int main(int argc, char **argv) {
  setvbuf(stdout, nullptr, _IOLBF, 0);
  read_tables(argv[1]);
  frame_cap = 64ull << 20;
  assert(unitary == 3 && fold && cap == 19 && nodes.size() == 40);
  Shape S = Shape{11, 4, 4}, V = Shape{10, 3, 3, 2}, D = Shape{9, 2, 2, 2, 2};
  Paths s(S, 0), v(V, 0), d(D, 0);
  Splits op(s), q(v), h(d);
  const auto c = s.spaces(13);
  Mat X;
  assert(argc == 2);
  // The prefix locates an economical witness in the reduction.
  // Lift using the full outgoing minor, including all packets.
  {
    Mat B = dense(op, s.spaces(12), c);
    Mat A = dense(op, c, s.spaces(14));
    printf("Dims B %d %d A %d %d\n", B.m, B.n, A.m, A.n);
    assert(Factor(Mat(B)).r == 2480 && Factor(Mat(A)).r == 5514);
    int width = 0;
    for (auto &[w, m] : c) {
      width += m;
      Factor f(Mat(A.col(0, width)));
      Mat t = f.kernel(), C(A.n, t.n);
      C.row(0, width).assign(t);
      Factor g(hcat(B, C));
      printf("signature %s %d ker %d rank %d\n", serial(w).c_str(), width, t.n,
             g.r);
      if (g.r > 2480) {
        assert(g.r == 2481);
        int chosen = g.cols[2480] - B.n;
        assert(chosen >= 0);
        printf("selected %d\n", chosen);
        X = Mat(C.col(chosen, 1));
        save("chosen", X);
        break;
      }
    }
  }
  assert(X.n == 1);
  auto x = scatter(X, c);
  assert(!gather(classical(op, x, 13)).any());
  ifstream cas("cas");
  Fan j(s, v, cas);
  // A noncycle tests the relative signs on the full first input.
  auto trial = zeros(c, 1);
  int t = 0;
  for (auto &[b, m] : trial)
    for (auto &k : m.buf)
      k = centre(t = mod(47 * t + 13));
  Mat check = gather(classical(q, j.run(trial, 13), 13));
  assert(check.any());
  check.view().plus(gather(j.run(classical(op, trial, 13), 14)));
  assert(!check.any());
  auto z = j.run(x, 13);
  for (auto &[w, m] : z)
    if (m.any())
      printf("image %s %d\n", serial(w).c_str(), m.m);
  assert(!gather(classical(q, z, 13)).any());
  save("image", gather(z));

  ifstream cas2("cas");
  Second k(v, d, cas2);
  auto w = k.run(z, 13);

  auto nz = [](const Mat &a) {
    return count_if(a.buf.begin(), a.buf.end(), [](int n) { return n != 0; });
  };
  auto &b = w.at(Shape{2, 2, 3});
  assert(b.m == 8879 && b.n == 1);
  assert(nz(b) == (P == 251 ? 8686 : 8691));
  assert(b[0][0] == (P == 251 ? 49 : -41));
  printf("Q1 squared BBC %d nonzero %ld first %d\n", b.m, nz(b), b[0][0]);
  save("projected", b);
  auto downstream = classical(h, w, 13);
  // The BC output can only receive from BBC for this witness.
  assert(!downstream.at(Shape{2, 3}).any());
  // A separate Ward test before imposing closedness. A quartic
  // letter would need extra active pairs and is excluded here.
  auto rhs = zeros(v.spaces(13), 1);
  int p = 0;
  for (auto &[w, m] : rhs)
    if (w == Shape({2, 2, 2, 3}))
      for (auto &t : m.buf)
        t = centre(p = mod(47 * p + 13));
  auto v1 = classical(h, k.run(rhs, 13), 13);
  auto v2 = k.run(classical(q, rhs, 13), 14);
  {
    Shape b = {2, 3};
    auto &m = v1.at(b);
    assert(m.any());
    printf("anti %s %ld %ld", serial(b).c_str(), nz(m), nz(v2.at(b)));
    m.view().plus(v2.at(b));
    assert(!m.any());
    printf(" remaining %ld\n", nz(m));
  }
}
