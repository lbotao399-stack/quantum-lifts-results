#include "cut.hpp"
#include "repack.hpp"

static void store_columns(const string &name, const Matrices &z) {
  ofstream out(name);
  for (const auto &[w, m] : z) {
    out << serial(w) << " " << m.m << " " << m.n << "\n";
    for (int i = 0; i < m.m; i++)
      for (int j = 0; j < m.n; j++)
        out << int(m[i][j]) << (j + 1 == m.n ? '\n' : ' ');
  }
  out.close();
  assert(out);
}
static Matrices read_columns(const string &name, const Dims &dims, int n) {
  ifstream in(name);
  auto z = zeros(dims, n);
  for (auto &[w, m] : z) {
    string label;
    int a, b;
    assert(in >> label >> a >> b && label == serial(w) && a == m.m && b == m.n);
    for (auto &v : m.buf) {
      int u;
      assert(in >> u && u == centre(u));
      v = centre(u);
    }
  }
  string trailing;
  assert(!(in >> trailing) && in.eof());
  return z;
}
#include "section.hpp"

static const Shape source = {7, 7, 7}, target = {6, 6, 6, 2};
static Mat images(bool grouped) {
  Paths s(source, 0), v(target, 0);
  v.factor_runs = grouped;
  Splits op(s), q(v);
  ifstream cas("casimir");
  Fan action(s, v, cas);
  const auto c = s.spaces(12);
  Mat C = gather(read_columns("GGG.cycles", c, 3));
  assert(C.m == 14502 && size_of(v.spaces(12)) == 453549);
  Mat Y(453549, 3);
  for (int i = 2; i >= 0; i--) {
    auto x = scatter(C.col(i, 1), c);
    closed(op, x, s.spaces(13));
    auto z = action.run(x, 12);
    Y.col(i, 1).assign(gather(z));
    printf("ordered first action, grouped %d column %d\n", int(grouped), i + 1);
  }
  return Y;
}
static Mat readimages() {
  Mat Y(453549, 3);
  ifstream in("action.bin", ios::binary);
  assert(in.read((char *)Y.buf.data(), Y.size()) && in.peek() == EOF);
  return Y;
}
static void check_dual(Splits &op, const Matrices &extra, const string &path) {
  auto &p = op.paths;
  auto L = read_columns(path, p.spaces(12), 1);
  Mat val = evaluate(L, extra);
  assert(val.m == 1 && val.n == 3 && !val[0][0] && !val[0][1] &&
         val[0][2] == 1);
  auto lo = p.spaces(11);
  assert(size_of(lo) == 247961);
  for (auto &[w, n] : lo) {
    Mat v(n, 1);
    for (auto &l : targets(w))
      if (L.count(l)) {
        op.apply(w, l, L.at(l), v, true);
        for (auto &[key, item] : p.parts)
          item.tools.clear();
      }
    assert(!v.any());
  }
  printf("%s kills all 247961 columns and pairs to 0 0 1\n", path.c_str());
}
static void regenerate(Splits &op, const Matrices &extra) {
  Mask prev;
  for (int y = 0; y < 11; y++) {
    Flow f(op, y, prev);
    if (y == 10)
      assert(f.rank == 70893 && f.k == 4);
    prev = std::move(f.piv);
    op.prune(y + 1);
    op.doubles.clear();
  }
  assert(augmented(op, 11, prev, extra) == 177067);
}
int main(int argc, char **argv) {
  setvbuf(stdout, nullptr, _IOLBF, 0);
  assert(argc == 2);
  string mode = argv[1];
  read_tables("table");
  frame_cap = 96ull << 20;
  assert(unitary == 3 && cap == 21 && fold && P == 251 && nodes.size() == 47);
  if (mode == "action") {
    auto Y = images(true);
    ofstream out("action.bin", ios::binary);
    assert(out.write((const char *)Y.buf.data(), Y.size()));
    out.close();
    assert(out);
    return 0;
  }
  Paths v(target, 0);
  v.factor_runs = true;
  Splits op(v);
  auto Y = readimages();
  if (mode == "compare") {
    auto A = images(false);
    Paths raw(target, 0);
    auto dims = raw.spaces(12);
    assert(dims == v.spaces(12));
    Repack change{raw, v, {}};
    assert(gather(change.convert(scatter(A, dims))).buf == Y.buf);
    puts("ungrouped action agrees in all 1360647 entries");
    return 0;
  }
  auto extra = scatter(Y, v.spaces(12));
  if (mode == "check") {
    closed(op, extra, v.spaces(13));
    puts("three closed images");
    check_dual(op, extra, "FFFB.dual");
  } else {
    assert(mode == "regenerate");
    regenerate(op, extra);
  }
}
