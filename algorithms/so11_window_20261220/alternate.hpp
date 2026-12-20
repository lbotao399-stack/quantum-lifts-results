#pragma once
// Independent presentation K/U(K): impose just the three traceless shifts,
// divide by explicit scalar-exact columns.  No scalar-shift projector or
// scalar-shift equation is used to construct the section or retraction.
void quotient_frame(const State &t, const Words &w, const Words &lower, Mat B,
                    BasisF &b) {
  auto marker = shadow(t, lower, 2);
  Mat H = Factor(assemble(t, lower, marker, 2)).kernel();
  Mat U = assemble(t, lower, w, 3);
  Mat W = mm(U, H);
  H.clear();
  U.clear();
  assert(!mm(B, W).any());
  Factor G(tr(W));
  Vec pivot = G.cols, keep = G.free;
  Vec cols(G.rows.begin(), G.rows.begin() + G.r);
  G.A.clear();
  W = select_cols(W, cols);
  Factor F(select_cols(B, keep));
  Mat X = F.kernel();
  for (int j : F.free)
    b.free.push_back(keep[j]);
  int h = X.n, n = dim(w);
  b.E = Mat(n, h);
  b.D = Mat(h, n);
  for (int i = 0; i < X.m; i++)
    copy_n(X[i], h, b.E[keep[i]]);
  if (!h)
    return;
  Mat M = mm(select_rows(W, b.free), invert(select_rows(W, pivot)));
  for (int i = 0; i < h; i++) {
    b.D[i][b.free[i]] = 1;
    for (int j = 0; j < int(pivot.size()); j++)
      b.D[i][pivot[j]] = -M[i][j];
  }
  assert(!mm(B, b.E).any() && !mm(b.D, W).any() && mm(b.D, b.E).view().isId());
}
