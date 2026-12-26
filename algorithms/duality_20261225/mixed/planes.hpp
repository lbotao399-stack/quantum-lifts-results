// Contract ordinary trace profiles inside the symmetrized singleton prefix.
// For the last (translated) factor keep the prescribed double packet.
const Terminal &powers(const Shape &t) {
  static map<Shape, Terminal> memo;
  auto [it, fresh] = memo.try_emplace(t);
  auto &z = it->second;
  if (!fresh)
    return z;
  if (info.count(t))
    for (int c = 0; c < int(verts.size()); c++)
      if (dim(t, c) && group(verts[c])) {
        z.offset[c] = z.n;
        z.n += dim(t, c);
      }
  if (!z.n)
    return z;
  if (t.empty()) {
    assert(z.n == 1);
    z.data = eye(1);
    return z;
  }
  vector<Mat> rows;
  for (int k = 2; k <= min(4, int(t[0])); k += 2)
    for (auto &s : back(t, k, false)) {
      const auto &a = powers(s);
      if (!a.data.m)
        continue;
      Mat u(a.data.m, z.n);
      for (auto &[c, j] : z.offset)
        sequences(t, c, s, {}, [&](const Step &p, int b, const Mat &E, int w) {
          int m = correlation(p, cyclic(k));
          if (m)
            addmul(u.col(j, dim(t, c)), a.data.col(a.offset.at(b), dim(s, b)),
                   E, centre(w * m));
        });
      if (u.any())
        rows.push_back(std::move(u));
    }
  if (!rows.empty()) {
    auto M = rowStack(rows, z.n);
    Factor f{Mat(M)};
    z.data = select_rows(M, Vec(f.rows.begin(), f.rows.begin() + f.r));
  }
  return z;
}
Mat allsymbols(const Space &A) {
  vector<Mat> rows;
  map<Step, EndMap> terms;
  assert(degree(A.t) - A.y == 1);
  for (auto &[key, f] : A.places.at(Shape{2}))
    terms[key.first][key.second] = &f;
  for (auto &[q, sections] : terms) {
    const auto &t = q.front();
    for (int k : {2, 4})
      for (auto &s : back(t, k - 1, false)) {
        auto &a = powers(s);
        if (!a.data.m)
          continue;
        Mat u(a.data.m, A.n);
        for (auto &[p, f] : sections) {
          int c = id.at(p.front());
          sequences(t, c, s, {p.back()},
                    [&](const Step &v, int b, const Mat &E, int w) {
                      int m = correlation(v, cyclic(k));
                      if (m)
                        for (auto &[j, h] : f->mix)
                          addmul(u.col(j, f->n),
                                 a.data.col(a.offset.at(b), dim(s, b)), E,
                                 centre(centre(w * m) * h));
                    });
        }
        if (u.any())
          rows.push_back(std::move(u));
      }
  }
  return rowStack(rows, A.n);
}
