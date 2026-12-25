#include "rank.hpp"
#include "slots.cpp"
#include <fstream>
pair<Mat, Mat> project_rhs(Factor &, View);
#include "contact.hpp"
static Mat cycles(Paths &H) {
  Splits op(H);
  auto c = H.spaces(8);
  Mat A = dense(op, c, H.spaces(9));
  Factor B(dense(op, H.spaces(7), c));
  assert(A.n == 4238 && A.m == 3358 && B.r == 2051 && Factor(Mat(A)).r == 2172);
  int width = 0;
  Mat basis(A.n, 0);
  for (auto &[w, n] : c) {
    width += n;

    Factor f(Mat(A.col(0, width)));
    Mat X = f.kernel(), D(A.n, X.n);
    D.row(0, width).assign(X);
    auto [t, z] = project_rhs(B, D);
    Factor h(std::move(z));
    printf("%s %s %d %d rank %d\n", serial(H.t).c_str(), serial(w).c_str(),
           width, X.n, h.r);
    if (h.r == 15) {
      auto V = hcat(basis, select_cols(D, h.cols));
      auto U = project_rhs(B, V).second;
      Factor d(std::move(U));
      assert(d.r == 15);
      auto a = select_cols(V, d.cols);
      assert(!mm(A, a).any());
      return a;
    }
    basis = select_cols(D, h.cols);
  }
  abort();
}
int main(int argc, char **argv) {
  setvbuf(stdout, nullptr, _IOLBF, 0);
  assert(argc == 2);
  read_tables(argv[1]);
  assert(unitary == 3 && fold && cap == 18 && nodes.size() == 40);
  Paths L(Shape(3, 3) + Shape(2, 2), 0), S(Shape(3, 3) + Shape(3, 2), 0),
      R(Shape(7, 2), 0), V(Shape(6, 2), 0);
  auto X = cycles(L);
  save("parent", X);
  auto C = markings(L, R, scatter(X, L.spaces(8)));
  Mat T = M2(V, R, 7, eye(size_of(V.spaces(7))));
  Splits p(R);
  auto B = dense(p, R.spaces(8), R.spaces(9));
  auto A = dense(p, R.spaces(9), R.spaces(10));
  for (int k : {0, 1}) {
    auto I = k ? hcat(hcat(B, T), C) : hcat(B, T);
    int b = Factor(Mat(I)).r;
    int o = Factor(mm(A, I)).r;
    printf("quadratic input %d with contacts %d rank %d out %d ambiguity %d\n",
           T.n, k, b, o, b - o - 958);
  }
  save("marked", C);
  save("T", T);
  save("boundary", B);
  save("outgoing", A);
  Mat P = M2(L, S, 8, X);
  Splits q(S);
  closed(q, scatter(P, S.spaces(10)), S.spaces(11));
  printf("product %d by %d on cochains\n", P.m, P.n);
  save("P", P);
  // Exclude previous pivot rows to save space.
  Mask mask;
  for (int i = 0; i < 9; i++) {
    Filter f(q, i, mask);
    mask = std::move(f.pivots);
    printf("earlier rank %d %d at %.1f sec %ld\n", i, f.rank, now(),
           resident());
    q.prune(i + 1);
  }
  int b = 0, tot = 0;
  for (auto &[w, n] : S.spaces(9)) {
    b += n - int(mask[w].size());
    tot += n;
  }
  assert(b == 17846);
  Mat D(P.m, b);
  Vec chosen;
  int j = 0, base = 0, head = 0;
  for (auto &[w, n] : S.spaces(9)) {
    Vec col(n, -1);
    for (int i : mask[w])
      col[i] = -2;
    for (int i = 0; i < n; i++)
      if (col[i] == -1) {
        col[i] = j++;
        chosen.push_back(base + i);
      } else
        col[i] = -1;
    base += n;
    head = 0;
    auto dest = targets(w);
    for (auto &[t, m] : S.spaces(10)) {
      if (find(dest.begin(), dest.end(), t) != dest.end())
        q.insert(w, t, col, D.row(head, m));
      head += m;
    }
  }
  assert(j == b && head == P.m);
  printf("factoring %d %d at %.1f secs %ld\n", D.m, D.n, now(), resident());
  Factor F(std::move(D));
  assert(F.r == b);
  auto [Z, U] = project_rhs(F, P);
  Factor G(std::move(U));
  assert(G.r == 6);
  printf("Last product rank %d, relations %zu\n", G.r, G.free.size());
  auto E = G.kernel();
  auto W = mm(Z, E);
  Mat K(tot, E.n);
  for (int i = 0; i < b; i++)
    copy_n(W[i], E.n, K[chosen[F.cols[i]]]);
  save("K", K);
  save("E", E);
  auto M = scatter(K, S.spaces(9));
  auto Y = zeros(S.spaces(10), K.n);
  for (auto &[w, J] : M)
    for (auto &t : targets(w))
      if (Y.count(t))
        q.apply(w, t, J, Y.at(t), false);
  Mat a = gather(Y);
  a.view().plus(mm(P, E), -1);
  assert(!a.any());
  printf("K %d by %d time %.1f peak %ld\n", K.m, K.n, now(), resident());
}
