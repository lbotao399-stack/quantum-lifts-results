if (m >= 256) {
  map<int, Vec> rows;
  for (int i = 0; i < m; i++)
    rows[b.group.at(i)].push_back(i);
  if (rows.size() > 1) {
    struct Block {
      Vec idx;
      Mat E, D;
    };
    vector<Block> pieces;
    int peak = 0, n = 0;
    // The integer keys are interned in encounter order. A stored basis must
    // also be readable after a different traversal of the smaller shapes.
    Vec order;
    for (auto &[key, idx] : rows)
      order.push_back(key);
    sort(order.begin(), order.end(),
         [&](int i, int j) { return rows.at(i).front() < rows.at(j).front(); });
    for (int key : order) {
      const auto &idx = rows.at(key);
      int h = idx.size();
      peak = max(peak, h);
      Mat u(h, h);
      for (int i = 0; i < h; i++) {
        auto a = q[idx[i]];
        for (int j = 0; j < h; j++) {
          u[i][j] = a[idx[j]];
          a[idx[j]] = 0;
        }
      }
      Factor f{Mat(u)};
      int r = f.r, z = 0;
      for (int i = 0; i < h; i++)
        z += u[i][i];
      assert(!mod(z - r));
      f.A.clear();
      if (!r)
        continue;
      f.rows.resize(r);
      auto E = select_cols(u, f.cols);
      auto D = mm(invert(select_rows(E, f.rows)), select_rows(u, f.rows));
      assert(mm(D, E).view().isId());
      pieces.push_back({idx, std::move(E), std::move(D)});
      n += r;
    }
    assert(!q.any());
    q.clear();
    b.n = n;
    if (!n || n == m)
      return;
    Vec labels;
    b.E = Mat(m, n);
    b.D = Mat(n, m);
    int pos = 0;
    for (auto &v : pieces) {
      for (int i = 0; i < v.E.m; i++) {
        int x = v.idx[i];
        copy_n(v.E[i], v.E.n, b.E[x] + pos);
        for (int j = 0; j < v.E.n; j++)
          b.D[pos + j][x] = v.D[j][i];
      }
      labels.insert(labels.end(), v.E.n, b.group[v.idx[0]]);
      pos += v.E.n;
    }
    assert(pos == n);
    b.group = std::move(labels);
    basisBytes += b.E.size() + b.D.size();
    if (m > 15000)
      cerr << "block " << m << " " << n << " " << peak << " "
           << active_bytes / 1000000 << " " << now() << endl;
    return;
  }
}
