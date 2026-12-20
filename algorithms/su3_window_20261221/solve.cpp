#include "../frontier_20261220/field.cpp"
// Column coordinates of the projection on the pivot columns, with the
// residual on the free rows. No storage of a second pivot array.
pair<Mat, Mat> project_rhs(Factor &F, View B) {
  assert(F.A.m == B.m);
  Mat Y = select_rows(B, F.rows);
  int k = B.n, r = F.r;
  if (k) {
    for (int s = 0; s < r; s += 1024) {
      int n = min(1024, r - s);
      solve(triangle(F, s, n, true, false), Y.row(s, n), true, true);
      for (int i = s + n; i < F.A.m; i += 1024) {
        int m = min(1024, F.A.m - i);
        Mat T(m, n);
        if (F.cols[s + n - 1] - F.cols[s] == n - 1)
          T.view().assign(F.A.sub(i, F.cols[s], m, n));
        else
          for (int a = 0; a < m; a++)
            for (int b = 0; b < n; b++)
              T[a][b] = F.A[i + a][F.cols[s + b]];
        addmul(Y.row(i, m), T, Y.row(s, n), -1);
      }
    }
    for (int e = r; e > 0;) {
      int n = min(1024, e), s = e - n;
      solve(triangle(F, s, n, false, false), Y.row(s, n), false, false);
      for (int i = 0; i < s; i += 1024) {
        int m = min(1024, s - i);
        Mat T(m, n);
        if (F.cols[s + n - 1] - F.cols[s] == n - 1)
          T.view().assign(F.A.sub(i, F.cols[s], m, n));
        else
          for (int a = 0; a < m; a++)
            for (int b = 0; b < n; b++)
              T[a][b] = F.A[i + a][F.cols[s + b]];
        addmul(Y.row(i, m), T, Y.row(s, n), -1);
      }
      e = s;
    }
  }
  return {Mat(Y.row(0, r)), Mat(Y.row(r, Y.m - r))};
}
