#pragma once
// A cut eliminates a pure block diagonal G first and B on the remaining rows.
// Keep one panel of LU in memory when running the transposed solve.
struct SavedBlock {
  int height, width;
  Vec rows, pivot;
  Factor f;
  Mat shared;
  long long offset;
  SavedBlock(FILE *tmp, const Group &g, Factor &&d)
      : height(d.A.m), width(d.A.n), rows(g.rows), pivot(g.piv),
        f(std::move(d)), shared(g.solve), offset(ftello(tmp)) {
    assert(offset >= 0 && int(pivot.size()) == f.r && shared.m == f.r);
    assert(fwrite(f.A.buf.data(), 1, f.A.size(), tmp) == f.A.size());
    f.A.clear();
  }
  void recover(FILE *tmp) {
    f.A = Mat(height, width);
    assert(!fseeko(tmp, offset, SEEK_SET));
    assert(fread(f.A.buf.data(), 1, f.A.size(), tmp) == f.A.size());
  }
};
struct SavedCut {
  Shape row, pure;
  Matrices earlier;
  Mat R;
  Vec chosen, loose;
  Mask fresh;
  int height;
  Factor reduced;
  vector<SavedBlock> group;
  shared_ptr<FILE> tmp;
  SavedCut(Shape l, Shape w, const Matrices &X, const Mat &R, const Vec &take,
           const Mask &add, int m)
      : row(l), pure(w), earlier(X), R(R), chosen(take), fresh(add), height(m),
        tmp(tmpfile(), fclose) {
    assert(tmp);
  }
  void save(const Group &g, Factor &&f) {
    group.emplace_back(tmp.get(), g, std::move(f));
  }
  void finish(const Vec &v, Factor &&f) {
    loose = v;
    reduced = std::move(f);
    assert(!fflush(tmp.get()));
  }
  Mat recover(const Matrices &rhs, const Mat &target) {
    Mat z(height, target.n), h(reduced.A.n, target.n);
    int k = R.n;
    if (k) {
      auto a = h.row(0, k);
      addmul(a, tr(R), target);
      for (auto &[w, v] : earlier)
        addmul(a, tr(v), rhs.at(w));
    }
    earlier.clear();
    for (auto &[w, t] : fresh) {
      h.row(k, t.size()).assign(select_rows(rhs.at(w), t));
      k += t.size();
    }
    assert(k == h.m);
    Mat req(chosen.size(), target.n);
    if (!chosen.empty())
      req = select_rows(rhs.at(pure), chosen);
    for (auto &g : group)
      if (g.f.r)
        addmul(h, tr(g.shared), select_rows(req, g.pivot), -1);
    auto y = reduced.dual(Mat(reduced.A.m - reduced.r, target.n),
                          select_rows(h, reduced.cols));
    for (int i = 0; i < y.m; i++)
      copy_n(y[i], y.n, z[loose[i]]);
    for (auto &g : group) {
      if (!g.f.r)
        continue;
      g.recover(tmp.get());
      auto &f = g.f;
      Mat seed(g.height - f.r, target.n);
      for (int i = f.r; i < g.height; i++)
        copy_n(z[g.rows[f.rows[i]]], target.n, seed[i - f.r]);
      Mat v = f.dual(seed, select_rows(req, g.pivot));
      for (int i = 0; i < v.m; i++)
        copy_n(v[i], v.n, z[g.rows[i]]);
      f.A.clear();
    }
    tmp.reset();
    return z;
  }
};
static SavedCut *recording = nullptr;
static Matrices extract(Splits &op, vector<SavedCut> &stack, int y,
                        const Matrices &extra, Mat target) {
  auto &p = op.paths;
  auto b = zeros(p.spaces(y), target.n);
  Matrices results;
  while (!stack.empty()) {
    auto &G = stack.back();
    Shape l = G.row;
    Mat z = G.recover(b, target);
    addmul(target, tr(extra.at(l)), z, -1);
    Mat neg = scale(Mat(z), -1);
    for (auto &[a, h] : b) {
      auto incidence = targets(a);
      if (find(incidence.begin(), incidence.end(), l) != incidence.end()) {
        op.apply(a, l, neg, h, true);
        for (auto &[key, v] : p.parts)
          v.tools.clear();
      }
    }
    printf("transpose %s %d rows %.2f s, %zu MiB\n", serial(l).c_str(), z.m,
           now(), active_bytes >> 20);
    results.emplace(l, std::move(z));
    stack.pop_back();
  }
  assert(!target.any() && !gather(b).any());
  return results;
}
