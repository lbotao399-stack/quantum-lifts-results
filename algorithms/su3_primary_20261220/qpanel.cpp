// Compose the Wick form on the complete independent image and on all prescribed
// columns.
#include "recipes.hpp"
#include "prefix.cpp"
#include "tail.cpp"
#include "differential.cpp"
#include "products.cpp"
#include "batch.hpp"

struct Op {
  int x;
  Mat A, B;
};
struct Cell {
  vector<Op> packets;
  int x;
  void append(Position dst, Position src, Q f, View A, View B, int origin) {
    Mat a = A.m ? Mat(A) : eye(src.n);
    assert(a.m == dst.n && a.n == src.n && B.m == dst.h && B.n == src.h);
    if (f != 0 && a.any() && B.any())
      packets.push_back({origin + src.x, std::move(a), scale(Mat(B), f)});
  }
  void reduce(prime::Mat &D) {
    for (auto &[start, L, R] : packets) {
      auto A = reduced(L), B = reduced(R);
      for (int i = 0; i < A.m; i++)
        for (int j = 0; j < A.n; j++)
          if (A[i][j]) {
            for (int r = 0; r < B.m; r++) {
              auto *row = D[x + i * B.m + r] + start + j * B.n;
              for (int s = 0; s < B.n; s++)
                if (B[r][s])
                  row[s] = prime::centre(row[s] + A[i][j] * B[r][s]);
            }
          }
    }
  }
  void emit(vector<Coeffs> &G, const Vec &ids, const Mat &S, const Mat &T,
            const Q &f) {
    vector<Mat> ST, TT;
    for (auto &[a, L, R] : packets) {
      ST.push_back(mm(S, L));
      TT.push_back(mm(T, R));
    }
    for (int t = 0; t < int(packets.size()); t++) {
      auto &[a, L, R] = packets[t];
      auto A = tr(L), B = tr(R);
      for (int u = 0; u < int(packets.size()); u++) {
        auto &v = packets[u];
        if (v.x > a)
          continue;
        Mat U = mm(A, ST[u]);
        if (!U.any())
          continue;
        Mat V = mm(B, TT[u]);
        if (!V.any())
          continue;
        for (int i = 0; i < U.m; i++)
          for (int j = 0; j < U.n; j++)
            if (U[i][j] != 0) {
              Q q = U[i][j] * f;
              for (int r = 0; r < V.m; r++) {
                int y = ids[a + i * V.m + r];
                if (y < 0)
                  continue;
                for (int s = 0; s < V.n; s++) {
                  int z = ids[v.x + j * V.n + s];
                  if (z < 0 || z > y || V[r][s] == 0)
                    continue;
                  G[y][z] += q * V[r][s];
                }
              }
            }
      }
    }
  }
};
map<Shape, int> starts(const Dims &d) {
  map<Shape, int> out;
  int x = 0;
  for (auto &[w, k] : d) {
    out[w] = x;
    x += k;
  }
  return out;
}
Q factor(const Shape &s, const Shape &w) {
  Q u = inv(ntab(s));
  for (int i = 1; i <= degree(s); i++)
    u *= i;
  for (int i = 0; i < len(w); i++) {
    int k = w[i];
    for (int j = 1; j < k; j++)
      u *= j * j;
    u *= k * (1 + count(w.begin(), w.begin() + i, k));
  }
  return u;
}
static void run(Shape t, int y, int r, int l, int h,
                const vector<Word> &paths) {
  Paths p(t, 1);
  string name = serial(t) + to_string(y);
  printf("rational %s %.3f\n", name.c_str(), now());
  auto a = p.spaces(y - 1), b = p.spaces(y);
  auto j = starts(a), k = starts(b);
  int m = size_of(a), n = size_of(b);
  printf("spaces %d %d %.3f %ld\n", m, n, now(), resident());
  Splits op(p);
  map<int, Cell> cells;
  for (auto &[w, q] : a)
    for (auto &v : targets(w))
      if (b.count(v)) {
        pieces(op, w, v,
               [&](Position dst, Position src, const Q &f, View A, View B) {
                 auto &g = cells[k.at(v) + dst.x];
                 g.x = k.at(v) + dst.x;
                 g.append(dst, src, f, A, B, j.at(w));
               });
      }
  printf("incoming cells %zu %.3f %ld\n", cells.size(), now(), resident());
  prime::Mat M(n, m);
  for (auto &[x, g] : cells)
    g.reduce(M);
  prime::Factor F(std::move(M));
  assert(F.r == r);
  F.A.clear();
  assert(is_sorted(F.cols.begin(), F.cols.end()));
  Vec ids(m, -1);
  for (int i = 0; i < r; i++)
    ids[F.cols[i]] = i;
  printf("pivots %d %.3f %ld\n", r, now(), resident());
  Mat A(n, h);
  if (t == decode("GDD") || t == decode("BBBBB"))
    A = source::load(p, b);
  else {
    assert(int(paths.size()) == h);
    A = prescribed(p, y, paths);
  }
  printf("columns %d %.3f %ld\n", h, now(), resident());
  auto c = p.spaces(y + 1);
  auto closed = zeros(c, h);
  for (auto &[w, q] : b)
    for (auto &v : targets(w))
      if (c.count(v))
        op.apply(w, v, A.row(k.at(w), q), closed.at(v), false);
  assert(!gather(closed).any());
  closed.clear();
  printf("exact closure %d rows %.3f %ld\n", size_of(c), now(), resident());
  Wick form(p);
  auto W = form.weight(b, A);
  auto top = mm(tr(A), W);
  if (t == decode("GDD")) {
    assert(top[0][0] == 18L * 2404682560L);
    cout << "raw Wick " << Q(top[0][0] / 18) << endl;
  }
  assert(top.buf == tr(top).buf);
  auto cross = zeros(a, h);
  for (auto &[w, q] : a)
    for (auto &v : targets(w))
      if (b.count(v))
        op.apply(w, v, W.row(k.at(v), b.at(v)), cross.at(w), true);
  auto T = select_rows(gather(cross), F.cols);
  printf("anchors and cross %.3f %ld\n", now(), resident());
  vector<Coeffs> G(r + h);
  for (int i = 0; i < r + h; i++)
    G[i].resize(i + 1);
  for (int i = 0; i < h; i++) {
    for (int s = 0; s < r; s++)
      G[r + i][s] = T[s][i];
    for (int s = 0; s <= i; s++)
      G[r + i][r + s] = top[i][s];
  }
  int done = 0;
  for (auto &[w, q] : b)
    for (auto &[key, u] : p.layout(w).entry) {
      auto [s, vertex] = key;
      auto row = cells.find(u.x + k.at(w));
      if (row == cells.end())
        continue;
      row->second.emit(G, ids, singlenorm(s, vertex),
                       form.tailnorm(s, vertex, w), factor(s, w));
      if (++done % 100 == 0)
        printf("blocks %d of %zu %.3f %ld\n", done, cells.size(), now(),
               resident());
    }
  assert(done == int(cells.size()));
  ofstream output(name + ".rows");
  output << n << ' ' << r << ' ' << l << ' ' << h << '\n';
  for (int u : F.cols)
    output << u << ' ';
  output << '\n';
  long nnz = 0;
  for (int i = 0; i < r + h; i++) {
    assert(G[i][i] > 0);
    for (int z = 0; z <= i; z++)
      if (G[i][z] != 0) {
        output << z << ' ' << G[i][z] << ' ';
        nnz++;
      }
    output << '\n';
  }
  output.close();
  assert(output);
  printf("emitted %s %ld %.3f %ld\n", name.c_str(), nnz, now(), resident());
}
int main(int argc, char **argv) {
  assert(argc == 2);
  setvbuf(stdout, nullptr, _IOLBF, 0);
  read_tables("adjoint");
  readMetric();
  if (string(argv[1]) == "BBBBB7") {
    run(decode("BBBBB"), 7, 42, 0, 1, {});
    return 0;
  }
  if (string(argv[1]) == "GDD10") {
    run(decode("GDD"), 10, 1073, 0, 1, {});
    return 0;
  }
  ifstream input("anchors.txt");
  string s;
  int y, n, l, h, z;
  while (input >> s >> y >> n >> l >> h >> z) {
    string line;
    getline(input, line);
    vector<Word> recipes;
    for (int i = 0; i < h; i++) {
      getline(input, line);
      istringstream in(line);
      Word w;
      string a;
      while (in >> a)
        w.push_back(decode(a));
      recipes.push_back(w);
    }
    if (s + to_string(y) == argv[1]) {
      run(decode(s), y, s == "FCCB" ? 4048 : (y == 7 ? 467 : 2174), l, h,
          recipes);
      return 0;
    }
  }
  return 1;
}
