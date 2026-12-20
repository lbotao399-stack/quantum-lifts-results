#include "recipes.hpp"
map<Word, Matrices> cacheRoute;
const Matrices &evaluateRecipe(const Word &w, int y) {
  auto [it, added] = cacheRoute.try_emplace(w);
  if (!added)
    return it->second;
  auto &R = it->second;
  Shape t = w.back();
  Paths p(t, bottom(y));
  auto s = p.spaces(y);
  if (w.size() == 1) {
    assert(len(t) == 1 && t[0] == y && (y == 2 || y == 3) && size_of(s) == 1);
    R = scatter(scale(eye(1), coupling[y]), s);
    auto g = Wick(p).weight(s, gather(R));
    int h = mm(tr(gather(R)), g)[0][0];
    assert(h == (y == 2 ? 16 : 40));
    return R;
  }
  Word v = w;
  v.pop_back();
  int k = degree(t) - degree(v.back());
  int m = y - (k == 1 ? 0 : k);
  Paths src(v.back(), bottom(m));
  R = zeros(s, 1);
  multiply(src, p, m, k, 0, evaluateRecipe(v, m), R);
  if (k > 1)
    for (auto &[name, B] : R)
      for (auto &u : B.buf)
        u = centre(u * coupling[k]);
  return R;
}
static void run(Shape t, int y, int r, int l, int h,
                const vector<Word> &paths) {
  Paths p(t, 1);
  auto a = p.spaces(y - 1), b = p.spaces(y), c = p.spaces(y + 1);
  int n = size_of(b);
  Splits op(p);
  printf("start %s %d %d %d %d\n", serial(t).c_str(), y, size_of(a), n,
         size_of(c));
  Mat B = dense(op, a, b);
  Factor incoming{Mat(B)};
  assert(incoming.r == r);
  B = select_cols(B, incoming.cols);
  incoming.A.clear();
  Mat L = dense(op, b, c);
  assert(!mm(L, B).any());
  if (!paths.empty()) {
    assert(int(paths.size()) == h);
    for (const auto &w : paths)
      B = hcat(B, gather(evaluateRecipe(w, y)));
    assert(!mm(L, B.col(r, h)).any());
    assert(Factor(std::move(L)).r == n - r - h);
  } else {
    auto R = source::load(p, b);
    auto v = mm(L, R);
    printf("closure %td\n",
           count_if(v.buf.begin(), v.buf.end(), [](int i) { return i != 0; }));
    assert(!v.any());
    B = hcat(B, R);
    assert(Factor(Mat(B)).r == r + h && Factor(std::move(L)).r == n - r - h);
  }
  printf("closed %d %d %.3f\n", B.m, B.n, now());
  Wick form(p);
  Mat K = form.weight(b, B);
  Mat G = mm(tr(B), K);
  assert(G.buf == tr(G).buf);
  if (t == decode("GDD")) {
    int raw = (P + mod(G[r][r] * inv(18))) % P;
    assert(raw == 2404682560L % P);
    printf("raw norm %d\n", raw);
  }
  int m = r + l, k = h - l;
  auto D = G.sub(0, 0, m, m);
  Factor f{Mat(D)};
  printf("Wick %d of %d %.3f\n", f.r, m, now());
  assert(f.r == m);
  Mat X = mm(f.inverse(), G.sub(0, m, m, k));
  Mat U = Mat(B.col(m, k));
  addmul(U, B.col(0, m), X, -1);
  auto V = form.weight(b, U);
  assert(!mm(tr(B.col(0, m)), V).any());
  Mat S = mm(tr(U), V);
  assert(S.buf == mm(tr(B.col(m, k)), V).buf && tr(S).buf == S.buf);
  // Use the literal highest-weight input and its induced radial metric.
  int g = t == decode("GDD")     ? 18
          : t == decode("BBBBB") ? 900
          : t == decode("FCCB")  ? 96
                                 : 216;
  S = scale(S, inv(g));
  int rank = Factor(Mat(S)).r;
  assert(rank == k);
  printf("form %s %d %d %d %d %d %d %d\n", serial(t).c_str(), P, y, n, r, l, k,
         rank);
  for (int i = 0; i < k; i++) {
    for (int j = 0; j < k; j++)
      printf("%s%d", j ? " " : "", (S[i][j] + P) % P);
    puts("");
  }
  printf("done %.3f %ld\n", now(), resident());
  flush_slots();
}
#include "controls.hpp"
int main(int argc, char **argv) {
  setvbuf(stdout, 0, _IOLBF, 0);
  read_tables("adjoint");
  readMetric();
  controls();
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
    if (argc == 1 || s == argv[1])
      run(decode(s), y, s == "FCCB" ? 4048 : (y == 7 ? 467 : 2174), l, h,
          recipes);
  }
  if (argc == 1 || string(argv[1]) == "BBBBB")
    run(decode("BBBBB"), 7, 42, 0, 1, {});
  if (argc == 1 || string(argv[1]) == "GDD")
    run(decode("GDD"), 10, 1073, 0, 1, {});
}
