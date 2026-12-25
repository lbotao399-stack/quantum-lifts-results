// Extract a square test for a split without storing the redundant columns.
// The output projection deletes the pivot columns of the next split.
// The deterministic tests are subsequently checked on all rows.
#include <random>
struct Fold {
  int width, retained;
  vector<vector<pair<int, int>>> columns;
  Vec indices;
  Fold(int n, const Vec &keep, int m, int extra)
      : width(keep.size() + extra), retained(keep.size()), columns(n),
        indices(m, -1) {
    assert(width <= n);
    mt19937 gen(24325);
    for (int j = 0; j < n; j++) {
      if (j < width)
        columns[j].emplace_back(j, 1);
      else
        for (int u = 0; u < 5; u++) {
          int e = gen() % width;
          int v = 1 + gen() % (P - 1);
          columns[j].emplace_back(e, centre(v));
        }
    }
    for (int j = 0; j < int(keep.size()); j++)
      indices.at(keep[j]) = j;
  }
  Mat expand_rows(const Mat &x) const {
    Mat m(columns.size(), x.n);
    for (int j = 0; j < m.m; j++)
      for (auto [e, h] : columns[j])
        m.row(j, 1).plus(x.row(e, 1), h);
    return m;
  }
  void add(Mat &a, View v, int i, int j, int h) const {
    for (int l = 0; l < v.n; l++)
      for (auto [e, f] : columns[j + l]) {
        int k = centre(h * f);
        auto *p = a[e];
        for (int u = 0; u < v.m; u++) {
          int b = indices[i + u];
          if (b >= 0)
            p[b] = centre(p[b] + k * v[u][l]);
        }
      }
  }
};
const Fold *folding = nullptr;
const Mat *apply_to = nullptr;
Mat result_matrix(int m, int n, bool transpose) {
  if (folding)
    return Mat(folding->width, folding->retained);
  if (apply_to)
    return Mat(m, apply_to->n);
  return Mat(transpose ? n : m, transpose ? m : n);
}
bool project_block(Mat &M, const Form &input, const Mat &v, int i, int h) {
  if (!folding && !apply_to)
    return false;
  for (auto [j, b] : input.mix) {
    int w = centre(h * b);
    if (folding)
      folding->add(M, v, i, j, w);
    else
      addmul(M.row(i, v.m), v, apply_to->row(j, v.n), w);
  }
  return true;
}
