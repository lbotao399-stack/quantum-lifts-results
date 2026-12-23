#include "batched.hpp"
#include "closepanel.hpp"
#include "solve.cpp"
#include "split.cpp"
void solve_open(View U, View D) { solve(U, D, false, false); }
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

static Matrices singlets(const Dims &dims) {
  auto x = zeros(dims, 3);
  ifstream in("HHH.seed", ios::binary);
  int cols;
  assert(in.read((char *)&cols, 4) && cols == 3);
  for (auto &[w, X] : x)
    assert(in.read((char *)X[0], X.size()));
  assert(in.peek() == EOF);
  return x;
}

static Matrices delta(Splits &q, const Matrices &x, int y) {
  auto hi = q.paths.spaces(y + 1);
  auto r = zeros(hi, x.begin()->second.n);
  for (auto &[w, z] : x)
    if (z.any())
      for (auto &l : targets(w))
        if (hi.count(l)) {
          if (w == add_one(l, 2))
            pair_panel(q, w, l, z, r.at(l));
          else
            q.apply(w, l, z, r.at(l), false);
          if (active_bytes > (size_t(1520) << 20))
            for (auto &[_, a] : q.paths.parts)
              a.tools.clear();
        }
  return r;
}

int main() {
  setvbuf(stdout, nullptr, _IOLBF, 0);
  read_tables("table");
  frame_cap = 112ull << 20;
  assert(P == 251 && unitary == 3 && fold);
  bool hhh = cap == 24;
  assert(hhh ? nodes.size() == 62 : cap == 22 && nodes.size() == 54);
  int count = hhh ? 3 : 4;
  Paths s(hhh ? Shape{8, 8, 8} : Shape{8, 7, 7}, 1),
      v(hhh ? Shape{7, 7, 7, 2} : Shape{7, 6, 6, 2}, 1);
  Splits S(s), V(v);
  auto x = hhh ? singlets(s.spaces(13))
               : read_columns("HGG.cycles", s.spaces(13), 4);
  for (auto &[w, T] : delta(S, x, 13))
    assert(!T.any());
  ifstream cas("casimir");
  Fan action(s, v, cas);
  auto target = v.spaces(13);
  assert(size_of(target) == (hhh ? 2104471 : 2347957));
  auto all = zeros(target, count);
  for (int i = count - 1; i >= 0; i--) {
    Matrices X;
    for (auto &[w, M] : x)
      X.emplace(w, Mat(M.col(i, 1)));
    auto Y = action.run(X, 13);
    for (auto &[w, M] : Y)
      all.at(w).col(i, 1).assign(M);
    printf("first action %d at %.3f mem%zu\n", i + 1, now(),
           active_bytes >> 20);
  }
  action.store.clear();
  for (auto &[w, m] : v.parts)
    m.tools.clear();
  for (auto &[w, T] : delta(V, all, 13))
    assert(!T.any());
  ofstream out("first.bin", ios::binary);
  for (auto &[w, M] : all)
    assert(out.write((char *)M[0], M.size()));
  out.close();
  assert(out);
  printf("%s source cycles and first images closed on %d and %d rows\n",
         hhh ? "three" : "four", size_of(s.spaces(14)), size_of(v.spaces(14)));
}
