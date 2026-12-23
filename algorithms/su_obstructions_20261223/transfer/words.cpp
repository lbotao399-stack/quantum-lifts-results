// clang-format off
#include "slots.cpp"
#include "solve.cpp"
#include "split.cpp"
#include "closepanel.hpp"
#include "streamcup.hpp"
#include "repack.hpp"
#include <fstream>
// clang-format on
void solve_open(View U, View D) { solve(U, D, false, false); }
using Location = pair<Shape, int>;
static Shape readshape(istream &in) {
  Shape s;
  assert(in >> s);
  for (auto &x : s) {
    assert(x > 64 && x <= 90);
    x -= 64;
  }
  return s;
}
static void closed(Paths &p, const Matrices &x, int y) {
  auto hi = p.spaces(y + 1);
  auto r = zeros(hi, x.begin()->second.n);
  Splits q(p);
  for (auto &[w, z] : x)
    if (z.any())
      for (auto &l : targets(w))
        if (hi.count(l)) {
          if (w == add_one(l, 2))
            pair_panel(q, w, l, z, r.at(l));
          else
            q.apply(w, l, z, r.at(l), false);
        }
  for (auto &[w, z] : r) {
    if (z.any())
      printf("not closed %s %s\n", serial(p.t).c_str(), serial(w).c_str());
    assert(!z.any());
  }
  printf("closed %s %d x %d\n", serial(p.t).c_str(), size_of(hi),
         x.begin()->second.n);
}
int main(int argc, char **argv) {
  setvbuf(stdout, nullptr, _IOLBF, 0);
  read_tables("table");
  frame_cap = 88ull << 20;
  assert(argc == 2);
  int extra = atoi(argv[1]);
  assert(extra == 0 || extra == 1);
  map<Location, Matrices> known;
  ifstream plan("plan");
  int count;
  assert(plan >> count && count > 0);
  long long compared = 0;
  for (int k = 0; k < count; ++k) {
    Shape t = readshape(plan);
    int y, n, e;
    assert(plan >> y >> n >> e);
    Paths dst(t, (y % 2) ^ extra);
    auto data = dst.spaces(y);
    auto &X = known[{t, y}];
    assert(X.empty());
    X = zeros(data, n);
    Vec placed(n);
    if (!e) {
      const bool dotted = !extra && n == 1 &&
                          ((serial(t) == "BBBBBAAA" && y == 7) ||
                           (serial(t) == "BBBBBBBB" && y == 9));
      if (dotted || extra || serial(t) == "HHG" || serial(t) == "IHG") {
        assert(dotted || (extra && serial(t) == "IEE" && y == 12 && n == 5) ||
               (extra && serial(t) == "GDD" && y == 10 && n == 1) ||
               (extra && serial(t) == "HEE" && y == 11 && n == 2) ||
               (!extra && serial(t) == "HHG" && y == 12 && n == 1) ||
               (!extra && serial(t) == "IHG" && y == 14 && n == 6));
        ifstream in(serial(t) + ".seed", ios::binary);
        int u;
        assert(in.read((char *)&u, 4) && u == n);
        for (auto &[w, V] : X)
          assert(in.read((char *)V[0], V.size()));
        assert(in.peek() == EOF);
        closed(dst, X, y);
        continue;
      }
      if (t.size() == 3) {
        assert(y == 12 && ((serial(t) == "GGF" && n == 2) ||
                           (serial(t) == "GGG" && n == 3)));
        Paths plain(t, 0);
        plain.factor_runs = false;
        auto B = zeros(plain.spaces(y), n);
        ifstream f(serial(t) + ".cycles");
        for (auto &[w, V] : B) {
          string label;
          int h, m;
          assert(f >> label >> h >> m && label == serial(w) && h == V.m &&
                 m == n);
          for (auto &v : V.buf) {
            int a;
            assert(f >> a);
            v = centre(a);
          }
        }
        string trailing;
        assert(!(f >> trailing) && f.eof());
        X = Repack{plain, dst, {}}.convert(B);
        closed(dst, X, y);
        continue;
      }
      assert(t.size() == 1 && n == 1 && y == t[0] && (y == 2 || y == 3));
      assert(size_of(data) == 1);
      X.begin()->second[0][0] = 1;
      continue;
    }
    printf("plan %d of %d %s %d %d x %d %.2f mem%zu\n", k + 1, count,
           serial(t).c_str(), y, size_of(data), n, now(), active_bytes >> 20);
    for (int ell = 0; ell < e; ell++) {
      Shape s = readshape(plan);
      int m, q;
      assert(plan >> m >> q && q > 0);
      int d = degree(t) - degree(s);
      assert(d > 0 && d <= 3 && horizontal(s, t) && m + (d > 1 ? d : 0) == y);
      Paths src(s, (m % 2) ^ extra);
      Vec in(q), out(q);
      for (int i = 0; i < q; i++) {
        assert(plan >> in[i] >> out[i]);
        assert(++placed.at(out[i]) == 1);
      }
      Matrices C;
      for (auto &[w, V] : known.at({s, m})) {
        for (int i : in)
          assert(i >= 0 && i < V.n);
        C[w] = select_cols(V, in);
      }
      auto B = zeros(data, q);
      StreamCup{src, dst, d, 0}.run_panel(C, B);
      if (size_of(data) < 15000) {
        auto check = zeros(data, q);
        multiply(src, dst, m, d, 0, C, check);
        for (auto &[w, M] : B) {
          if (check.at(w).buf != M.buf)
            printf("different %s to %s %s\n", serial(s).c_str(),
                   serial(t).c_str(), serial(w).c_str());
          assert(check.at(w).buf == M.buf);
          compared += M.size();
        }
      }
      for (auto &[w, M] : B)
        for (int i = 0; i < q; i++)
          X.at(w).col(out[i], 1).assign(M.col(i, 1));
    }
    for (int i : placed)
      assert(i == 1);
    if (k + 1 == count || size_of(data) < 12000)
      closed(dst, X, y);
    if (k + 1 == count) {
      ofstream f("marked.bin", ios::binary);
      for (auto &[w, A] : X)
        assert(f.write((char *)A[0], A.size()));
      f.close();
      assert(f);
    }
    flush_slots();
  }
  string h;
  assert(!(plan >> h) && plan.eof());
  printf("old product comparisons %lld\n", compared);
  printf("all products %.2f\n", now());
}
