// Compiled after the signed product and parent reconstruction routines.
static Matrices change_columns(const Matrices &U, View q) {
  Matrices Z;
  for (const auto &[s, M] : U)
    Z.emplace(s, mm(M, q));
  return Z;
}
static void store_columns(const string &key, const Matrices &U) {
  ofstream out(key, ios::binary);
  for (const auto &[s, M] : U) {
    out << serial(s) << " " << M.m << " " << M.n << "\n";
    for (int i = 0; i < M.m; i++) {
      for (int j = 0; j < M.n; j++)
        out << int(M[i][j]) << (j + 1 == M.n ? '\n' : ' ');
    }
  }
  out.close();
  assert(out);
}
static void entries(const string &title, View a) {
  printf("%s", title.c_str());
  for (int i = 0; i < a.m; i++)
    for (int j = 0; j < a.n; j++)
      printf(" %d", int(a[i][j]));
  printf("\n");
}
static Matrices basis12(Paths &p, const Matrices &test, int inc, int out, int h,
                        int extra) {
  Splits op(p);
  Mask past;
  for (int y = 0; y < 11; y++) {
    Filter stage(op, y, past);
    past = std::move(stage.pivots);
    op.prune(y + 1);
  }
  Filter R(op, 11, past);
  assert(R.rank == inc && R.free.empty());
  R.thin();
  Filter E(op, 12, R.pivots);
  assert(E.rank == out && int(E.free.size()) == h);
  Matrices v = E.right(), l = R.left(E.free);
  closed(op, v, E.image);
  closed(op, l, R.domain, true);
  closed(op, test, E.image);
  assert(evaluate(l, v).view().isId());
  Mat q = evaluate(l, test);
  assert(Factor(Mat(q)).r == h - extra);
  string key = serial(p.t);
  printf("%s %d %d %d %d\n", key.c_str(), inc, out, h, extra);
  entries(key + " projection", q);
  Mat Q = hcat(q, eye(h));
  Vec cols;
  for (int j = 0; j < Q.n && int(cols.size()) < h; j++) {
    cols.push_back(j);
    if (Factor(select_cols(Q, cols)).r < int(cols.size()))
      cols.pop_back();
  }
  assert(int(cols.size()) == h);
  printf("%s selected", key.c_str());
  for (auto x : cols)
    printf(" %d", x);
  printf("\n");
  Mat Y = select_cols(Q, cols);
  auto Z = scatter(select_cols(hcat(gather(test), gather(v)), cols), E.domain);
  auto L = change_columns(l, tr(invert(std::move(Y))));
  closed(op, Z, E.image);
  closed(op, L, R.domain, true);
  assert(evaluate(L, Z).view().isId());
  Mat probe = evaluate(L, test);
  if (extra)
    assert(!probe.row(h - extra, extra).any());
  entries(key + " checks", probe);
  store_columns(key + ".cycles", Z);
  store_columns(key + ".dual", L);
  return Z;
}
int main(int argc, char **argv) {
  assert(argc == 3);
  read_tables(argv[1]);
  assert(fold && unitary == 3 && P == 251);
  frame_cap = 96ull << 20;
  setvbuf(stdout, nullptr, _IOLBF, 0);
  ifstream in(argv[2]);
  int n;
  assert(in >> n);
  for (int i = 0; i < n; i++) {
    restore(in);
    flush_slots();
  }
  int y, b, extra, count;
  assert((in >> n) && n == 1);
  Shape t = diagram(in);
  assert(serial(t) == "GFF" && (in >> y >> b >> extra >> count) && y == 12 &&
         !b && !extra && count == 2);
  Paths g(t, 0);
  auto test = zeros(g.spaces(12), 0);
  for (int j = 0; j < count; j++) {
    auto s = diagram(in);
    int a, m, k, start, h;
    assert((in >> a >> m >> k >> start >> h) && a == 1 && m == 9 && k == 3 &&
           start == 0 && h == 2);
    auto z = product(g, y, s, a, m, k, 0, h);
    test = concat(test, z, series(h));
  }
  in >> ws;
  assert(in.eof());
  auto x = basis12(g, test, 8705, 13938, 2, 1);
  t[1]++;
  Paths f(t, 0);
  auto a = zeros(f.spaces(12), 2);
  multiply(g, f, 12, 1, 0, x, a);
  auto w = basis12(f, a, 9187, 18844, 2, 0);
  t[2]++;
  Paths d(t, 0);
  auto c = zeros(d.spaces(12), 2);
  multiply(f, d, 12, 1, 0, w, c);
  auto z = basis12(d, c, 4125, 10374, 3, 1);
  return 0;
}
