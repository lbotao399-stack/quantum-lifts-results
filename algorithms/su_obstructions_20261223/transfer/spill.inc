
// A final row packet never needs an explicit kernel. Factor pure columns
// a panel at a time. For later panels retain just the row exchanges and
// the strictly lower trapezoid in each factorization.
struct PanelFactor {
  Mat stored;
  shared_ptr<FILE> spool;
  int rows, rank;

  vector<pair<int, int>> swaps;
  PanelFactor(Factor &&f, Vec &order, int base) {
    assert(f.r);
    const int m = f.A.m, r = f.r;
    if (r == f.A.n)
      stored = std::move(f.A);
    else
      stored = select_cols(f.A, f.cols);
    rows = stored.m;
    rank = stored.n;
    if (active_bytes >
        (size_t(getenv("KEEP") ? atoi(getenv("KEEP")) : 448) << 20)) {
      spool = shared_ptr<FILE>(tmpfile(), fclose);
      assert(spool);
      assert(fwrite(stored.buf.data(), 1, stored.size(), spool.get()) ==
             stored.size());
      assert(!fflush(spool.get()));
      stored.clear();
    }
    Vec old = series(m), at = old;
    for (int i = 0; i < m; i++) {
      int u = f.rows[i];
      int j = at[u];
      if (i == j)
        continue;
      assert(j > i);
      swaps.emplace_back(i, j);
      swap(at[old[i]], at[old[j]]);
      swap(old[i], old[j]);
      swap(order[base + i], order[base + j]);
    }
    assert(old == f.rows);
  }
  View reduce(View M) const {
    assert(rows == M.m);
    Mat scratch;
    View L = stored;
    if (spool) {
      scratch = Mat(rows, rank);
      assert(!fseek(spool.get(), 0, SEEK_SET));
      assert(fread(scratch.buf.data(), 1, scratch.size(), spool.get()) ==
             scratch.size());
      L = scratch;
    }
    for (auto [i, j] : swaps)
      swap_ranges(M[i], M[i] + M.n, M[j]);
    int r = L.n;
    View top = M.row(0, r), tail = M.row(r, M.m - r);
    if (M.n) {
      solve(L.row(0, r), top, true, true);
      addmul(tail, L.row(r, L.m - r), top, -1);
    }
    return tail;
  }
};

static int streamed(Group &g, const Vec &take, const Vec &where, const Vec &ir,
                    const Vec &ic, View B, Vec &piv, Vec &loose,
                    int panel_width, bool need) {
  int m = g.rows.size(), n = g.cols.size();
  assert(is_sorted(g.cols.begin(), g.cols.end()));
  assert(is_sorted(take.begin(), take.end()));

  // The pivot columns are [upper prefix, square LU, lower tail].
  // Park the upper prefix separately so the forward sweep never reads it.
  struct Up {
    long offset;
    int base, count;
    Mat diag;
  };
  vector<Up> back;
  vector<pair<int, Mat>> free_images;
  Vec depend;
  shared_ptr<FILE> top;
  if (need) {
    top = shared_ptr<FILE>(tmpfile(), fclose);
    assert(top);
  }
  vector<PanelFactor> levels;
  Vec order = g.rows;
  int r = 0;
  auto reduce = [&](View X) {
    for (const auto &q : levels)
      X = q.reduce(X);
    assert(X.m == m - r);
    return X;
  };
  if (detail)
    printf(" streaming %d x %d + %d live %zu MiB\n", m, n, B.n,
           active_bytes >> 20);
  for (int start = 0; start < n && (need || r < m); start += panel_width) {
    int w = min(n - start, panel_width);
    int low = take[g.cols[start]], high = take[g.cols[start + w - 1]];
    Mat M(m, w);
    for (const Piece &p : g.pieces) {
      auto &a = p.a, &b = p.b;
      if (high < b.x || low >= b.x + b.size())
        continue;
      int first = max(0, (low - b.x) / b.h),
          last = min(b.n, 1 + (high - b.x) / b.h);
      for (int j = first; j < last; j++) {
        int pos = b.x + j * b.h + p.first;
        for (int i = 0; i < a.n; i++) {
          int row = ir[a.x + i * a.h + p.i];
          if (row < 0 || !p.P[i][j])
            continue;
          auto d = M[row];
          int f = centre(p.f * p.P[i][j]);
          for (int k = 0; k < p.R.n; k++)
            if (p.R[0][k]) {
              int u = where[pos + p.step * k];
              if (u < 0)
                continue;
              int col = ic[u] - start;
              if (col < 0 || col >= w)
                continue;
              auto &z = d[col];
              z = centre(z + f * p.R[0][k]);
            }
        }
      }
    }
    View X = reduce(M);
    Mat v = r ? Mat(X) : std::move(M);
    if (!need)
      M.clear();
    Factor F(std::move(v));
    int add = F.r;

    if (need) {
      if (add) {
        auto off = ftell(top.get());
        assert(off >= 0);
        if (r) {
          Mat T = select_cols(M.row(0, r), F.cols);
          assert(fwrite(T[0], 1, T.size(), top.get()) == T.size());
        }
        back.push_back({off, r, add, F.upper()});
        for (int j : F.cols)
          g.piv.push_back(g.cols[start + j]);
      }
      if (!F.free.empty()) {
        int q = F.free.size();
        Mat W(r + add, q);
        if (r)
          W.row(0, r).assign(select_cols(M.row(0, r), F.free));
        for (int i = 0; i < add; i++)
          for (int j = 0; j < q; j++)
            if (F.free[j] > F.cols[i])
              W[r + i][j] = F.A[i][F.free[j]];
        free_images.emplace_back(depend.size(), std::move(W));
        for (int j : F.free)
          depend.push_back(start + j);
      }
      M.clear();
    }
    if (add) {
      levels.emplace_back(std::move(F), order, r);
      r += add;
    }
    if (detail && n > 30000 &&
        ((start / panel_width) % 8 == 0 || start + w == n))
      printf(" streamed %d/%d rank %d CPU %.1f mem%zu\n", start + w, n, r,
             now(), active_bytes >> 20);
  }
  piv.insert(piv.end(), order.begin(), order.begin() + r);
  loose.insert(loose.end(), order.begin() + r, order.end());

  if (need) {
    assert(int(g.piv.size()) == r && int(depend.size()) == n - r);
    Mat R(r, B.n + n - r);
    if (B.n) {
      Mat W = select_rows(B, g.rows);
      View X = reduce(W);
      R.col(0, B.n).assign(W.row(0, r));
      for (int i = 0; i < m - r; i++)
        copy_n(X[i], B.n, B[order[r + i]]);
    }
    levels.clear();
    for (auto &[j, W] : free_images)
      R.sub(0, B.n + j, W.m, W.n).plus(W, -1);
    free_images.clear();
    if (R.n)
      for (auto it = back.rbegin(); it != back.rend(); ++it) {
        auto &[offset, base, k, diag] = *it;
        solve(diag, R.row(base, k), false, false);
        diag.clear();
        if (base) {
          Mat Z(base, k);
          assert(fseek(top.get(), offset, SEEK_SET) == 0);
          assert(fread(Z[0], 1, Z.size(), top.get()) == Z.size());
          addmul(R.row(0, base), Z, R.row(base, k), -1);
        }
      }
    g.solve = Mat(R.col(0, B.n));
    g.kernel = Mat(n, n - r);
    for (int j = 0; j < n - r; j++)
      g.kernel[depend[j]][j] = 1;
    for (int i = 0; i < r; i++)
      copy_n(R[i] + B.n, n - r, g.kernel[ic[g.piv[i]]]);
  } else if (B.n && m > r) {
    Mat W = select_rows(B, g.rows);
    View X = reduce(W);
    for (int i = 0; i < m - r; i++)
      copy_n(X[i], B.n, B[order[r + i]]);
  }
  return r;
}
