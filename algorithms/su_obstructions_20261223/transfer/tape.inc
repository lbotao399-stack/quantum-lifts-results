#include "closepanel.hpp"
#include <fstream>
struct Snapshot {
  int prior, width, shortwidth;
  Shape packet;
  Vec indices;
  Mask added;
  Mat left, right;
  shared_ptr<FILE> channel;
  static void write(FILE *f, const Mat &M) {
    assert(fwrite(&M.m, sizeof(int), 1, f) == 1);
    assert(fwrite(&M.n, sizeof(int), 1, f) == 1);
    if (M.size())
      assert(fwrite(M[0], 1, M.size(), f) == M.size());
  }
  static Mat read(FILE *f) {
    int m, n;
    assert(fread(&m, sizeof(int), 1, f) == 1);
    assert(fread(&n, sizeof(int), 1, f) == 1);
    Mat M(m, n);
    if (M.size())
      assert(fread(M[0], 1, M.size(), f) == M.size());
    return M;
  }
  Snapshot(int k, Shape w, const Vec &chosen, const Mask &fresh, Cut &cut)
      : prior(k), width(cut.free), shortwidth(cut.K.n), packet(w),
        indices(chosen), added(fresh), channel(tmpfile(), fclose) {
    assert(channel);
    write(channel.get(), cut.K);
    write(channel.get(), cut.V);
    assert(!fflush(channel.get()));
  }
  void descend(Mat &A, Matrices &solution) {
    assert(A.m == width);
    auto in = channel.get();
    assert(!fseek(in, 0, SEEK_SET));
    auto K = read(in), V = read(in);
    assert(V.m == int(indices.size()) && V.n == width && K.n == shortwidth);
    Mat H = mm(K, A.row(0, shortwidth));
    int start = prior;
    for (auto &[t, u] : added) {
      addcolumn(solution.at(t), H.row(start, u.size()), u, 0);
      start += u.size();
    }
    assert(start == H.m);
    if (!indices.empty())
      addcolumn(solution.at(packet), mm(V, A), indices, 0);
    A = Mat(H.row(0, prior));
    channel.reset();
  }
};
static Matrices read_columns(Paths &p, int y) {
  auto dst = p.spaces(y + 1);
  int count = getenv("COLUMNS") ? atoi(getenv("COLUMNS")) : 0;
  Matrices columns = zeros(dst, count);
  if (count) {
    assert(getenv("EXTRA"));
    ifstream f(getenv("EXTRA"), ios::binary);
    assert(f);
    for (auto &[t, v] : columns)
      assert(f.read((char *)v[0], v.size()));
    assert(f.peek() == EOF);
  }
  return columns;
}
static void solve_check(Splits &op, int y, const Matrices &extra,
                        vector<Snapshot> &stack, Mat &R) {
  auto &p = op.paths;
  auto lo = p.spaces(y), hi = p.spaces(y + 1);
  int k = R.n, r = Factor(Mat(R)).r;
  printf("augmented %d from %d excluding %d\n", k, r, R.m - r);
  for (int i = 0; i < R.m; i++) {
    printf("image %d :", i);
    for (int j = 0; j < R.n; j++)
      printf(" %d", int(R[i][j]));
    puts("");
  }
  auto solution = zeros(lo, k);
  auto T = eye(k);
  for (auto it = stack.rbegin(); it != stack.rend(); ++it)
    it->descend(T, solution);
  assert(T.buf == R.buf);
  auto result = zeros(hi, k);
  for (auto &[w, z] : solution)
    for (const auto &l : targets(w))
      if (hi.count(l)) {
        if (w == add_one(l, 2))
          pair_panel(op, w, l, z, result.at(l));
        else
          op.apply(w, l, z, result.at(l), false);
        if (active_bytes > (size_t(1650) << 20))
          for (auto &[_, a] : p.parts)
            a.tools.clear();
      }
  for (auto &[l, V] : result) {
    addmul(V, extra.at(l), R);
    if (V.any())
      printf("failed check %s\n", serial(l).c_str());
    assert(!V.any());
  }
  printf("verified on all %d rows at %.3f\n", size_of(hi), now());

  ofstream out("solution.bin", ios::binary);
  assert(out.write((char *)&k, sizeof(k)));
  if (R.size())
    assert(out.write((char *)R[0], R.size()));
  for (auto &[w, V] : solution)
    if (V.size())
      assert(out.write((char *)V[0], V.size()));
  out.close();
  assert(out);
}
