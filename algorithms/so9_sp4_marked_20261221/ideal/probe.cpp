#include "matrices.cpp"
// Form only the linear combinations needed for a witness.
Mat test_space(const Space &a, const Space &b, bool left, int n) {
  auto q = action(a, b, SPLIT, !left);
  uint64_t x = 31;
  Factor L{std::move(q)};
  Mat seed(L.A.m - L.r, n);
  for (auto &w : seed.buf) {
    x = x * 6364136223846793005ULL + 1;
    w = centre((x >> 32) % P);
  }
  Mat T = L.dual(seed, Mat(L.r, n));
  cout << "projection " << serial(a.t) << " rank " << L.r << " codimension "
       << seed.m << " cpu " << now() << " rss " << resident() << endl;
  return T;
}
void probe(Shape t, Shape s) {
  int y = degree(t) - 2;
  Space A(t, y), B(t, y + 1), C(s, y), E(s, y - 1);
  auto X = test_space(A, B, false, 3);
  auto Z = test_space(E, C, true, 3);
  // Replay the forward classical matrices without the echelon form.
  assert(!mm(action(A, B, SPLIT), X).any());
  assert(!mm(tr(Z), action(E, C, SPLIT)).any());
  Space D(s, y + 1);
  auto U = action(A, C, FIRST);
  auto value = mm(U, X);
  U.clear();
  assert(!mm(action(C, D, SPLIT), value).any());
  auto h = mm(tr(Z), value);
  assert(Factor(Mat(h)).r == 1);
  cout << "sample " << serial(t) << " " << serial(s) << " " << Factor(Mat(h)).r
       << " entries ";
  for (int k : h.buf)
    cout << k << " ";
  cout << "cpu " << now() << " rss " << resident() << endl;
}
int main(int argc, char **argv) {
  P = atoi(argv[2]);
  readin(argv[1]);
  for (int i = 3; i < argc; i += 2)
    probe(shape(argv[i]), shape(argv[i + 1]));
}
