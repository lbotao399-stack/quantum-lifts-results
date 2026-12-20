#include "census.hpp"

FILE *result = nullptr;
using Source = tuple<Shape, int, int>;
static map<Source, tuple<int, int, int>> records;

static string name(const Shape &t, int b, int y) {
  return "g" + serial(t) + "-" + to_string(b) + "-" + to_string(y);
}
void Data::save(const Paths &p, int y) const {
  assert(all >= generated && generated >= stable);
  if (!all)
    return;
  records[{p.t, p.goal, y}] = {stable, generated, all};
  FILE *file = fopen(name(p.t, p.goal, y).c_str(), "wb");
  assert(file);
  for (auto &[w, m] : X) {
    assert(m.n == all);
    assert(fwrite(m.buf.data(), 1, m.size(), file) == m.size());
  }
  assert(fclose(file) == 0);
}

static Matrices load(Paths &p, int y, int low, int high) {
  auto [s, u, h] = records.at({p.t, p.goal, y});
  assert(0 <= low && low < high && high <= h);
  auto d = p.spaces(y);
  auto out = zeros(d, high - low);
  FILE *f = fopen(name(p.t, p.goal, y).c_str(), "rb");
  assert(f);
  for (auto &[w, M] : out) {
    Mat v(M.m, h);
    assert(fread(v.buf.data(), 1, v.size(), f) == v.size());
    M.view().assign(v.col(low, high - low));
  }
  assert(fgetc(f) == EOF);
  assert(fclose(f) == 0);
  return out;
}
void dump(const Matrices &X) {
  fprintf(result, "[");
  bool first = true;
  for (auto &[w, M] : X) {
    if (!first)
      fprintf(result, ",");
    first = false;
    fprintf(result, "[");
    show(result, w);
    fprintf(result, ",[");
    for (size_t i = 0; i < M.size(); i++)
      fprintf(result, "%s%d", i ? "," : "", int(M.buf[i]));
    fprintf(result, "]]");
  }
  fprintf(result, "]");
}
static Matrices concat(const Matrices &a, const Matrices &b,
                       const Vec &columns) {
  Matrices v;
  for (auto &[w, X] : a)
    v[w] = hcat(X, select_cols(b.at(w), columns));
  return v;
}

Generated::Generated(Paths &p, int y, const Dims &space, int h,
                     const Matrices *L, const Matrices *R, const Mat *B) {
  assert(h);
  bool independent = B != nullptr;
  int d = degree(p.t);
  // The full scalar top at an SU node is stable by the ordinary
  // commuting quotient. For G2 start only at basic degrees 2 and 6.
  bool top = y == d && (unitary || (len(p.t) == 1 && (d == 2 || d == 6)));
  if (top && (!independent || !unitary || d <= 3)) {
    if (independent) {
      assert(h == size_of(space));
      data.X = scatter(eye(h), space);
    } else
      data.X = *R;
    data.stable = data.generated = data.all = h;
    fprintf(result, "\"basic\":%d", h);
    return;
  }
  // Make a product only on a smaller diagram, with the row of a
  // basic invariant or a newly translated slot on the right.
  using Item = tuple<int, Shape, int, int, int>;
  vector<Item> choices;
  for (auto &s : diagrams) {
    int n = d - degree(s);
    if (n <= 0)
      break;
    if (!degree(s) || !horizontal(s, p.t))
      continue;
    if (n > 1 && (unitary ? (n > 3) : (n != 2 && n != 6)))
      continue;
    int m = y - (n > 1 ? n : 0);
    int b = parent(p.goal, fold && n > 1 && n % 2);
    if (!records.count({s, b, m}))
      continue;
    int limit = n == 1 ? 1 : dim(Shape(1, char(n)), fold * (n % 2));
    for (int j = 0; j < limit; j++)
      choices.emplace_back(n, s, b, m, j);
  }
  sort(choices.begin(), choices.end());
  if (independent)
    reverse(choices.begin(), choices.end());
  fprintf(result, "\"parents\":[");
  bool first = true;
  int used = 0;
  data.X = zeros(space, 0);
  Mat pairing(h, 0);
  vector<Mat> columns;
  vector<Item> imports;
  // The second route appends all generated columns to the actual
  // unreduced incoming matrix, without using the primary pivots.

  auto append = [&](const Item &route, int low, int high) {
    auto &[n, s, b, m, k] = route;
    if (low == high)
      return;
    Paths input(s, b);
    Matrices src = load(input, m, low, high), dst = zeros(space, high - low);
    multiply(input, p, m, n, k, src, dst);
    if (independent) {
      columns.push_back(gather(dst));
      for (int j = low; j < high; j++)
        imports.emplace_back(n, s, b, j, k);
      return;
    }
    Mat z = hcat(pairing, evaluate(*L, dst));
    Factor r{Mat(z)};
    Vec chosen;
    for (int j = 0; j < used; j++)
      assert(r.cols[j] == j);
    for (int j = used; j < r.r; j++)
      chosen.push_back(r.cols[j] - used);
    if (chosen.empty())
      return;
    if (!first)
      fputc(',', result);
    first = false;
    fprintf(result, "[");
    show(result, s);
    fprintf(result, ",%d,%d,%d,%d,[", b, m, n, k);
    for (int j = 0; j < int(chosen.size()); j++)
      fprintf(result, "%s%d", j ? "," : "", chosen[j] + low);
    fprintf(result, "]]");
    pairing = select_cols(z, r.cols);
    data.X = concat(data.X, dst, chosen);
    used = r.r;
    assert(used <= h);
  };
  for (auto &x : choices) {
    auto &[n, s, b, m, k] = x;
    auto [u, v, w] = records.at({s, b, m});
    append(x, 0, u);
    if (!independent && used == h)
      break;
  }
  if (independent) {
    Mat full(B->m, B->n + imports.size());
    full.col(0, B->n).assign(*B);
    int off = B->n;
    for (auto &block : columns) {
      full.col(off, block.n).assign(block);
      off += block.n;
    }
    assert(off == full.n);
    columns.clear();
    Factor f{Mat(full)};
    Vec chosen;
    for (int j : f.cols)
      if (j >= B->n) {
        int col = j - B->n;
        chosen.push_back(j);
        auto &[n, s, b, u, k] = imports[col];
        if (!first)
          fputc(',', result);
        first = false;
        fprintf(result, "[");
        show(result, s);
        fprintf(result, ",%d,%d,%d,%d,[%d]]", b, y - (n > 1 ? n : 0), n, k, u);
      }
    used = chosen.size();
    assert(used <= h);
    data.X = scatter(select_cols(full, chosen), space);
    data.stable = data.generated = data.all = used;
    fprintf(result, "]");
    return;
  }
  data.stable = used;
  // Additional proper products can use a nonstable cohomology class.
  // Translate earlier products or multiply any class by a basic row.
  if (used < h)
    for (auto &x : choices) {
      auto &[n, s, b, m, k] = x;
      auto [u, v, w] = records.at({s, b, m});
      append(x, u, n == 1 ? v : w);
      if (used == h)
        break;
    }
  data.generated = used;
  fprintf(result, "]");
  if (used < h) {
    Mat M = hcat(pairing, eye(h));
    Factor f{Mat(M)};
    assert(f.r == h);
    Vec take;
    for (int j = used; j < h; j++)
      take.push_back(f.cols[j] - used);
    Mat D = tr(invert(select_cols(M, f.cols)));
    auto selected = concat(zeros(space, 0), *R, take);
    Matrices dual;
    for (auto &[w, V] : *L)
      dual[w] = mm(V, D.col(used, h - used));
    assert(!evaluate(dual, data.X).any() &&
           evaluate(dual, selected).view().isId());
    fprintf(result, ",\"complement\":");
    dump(selected);
    fprintf(result, ",\"dual\":");
    dump(dual);
    data.X = concat(data.X, *R, take);
  }
  data.all = h;
}
