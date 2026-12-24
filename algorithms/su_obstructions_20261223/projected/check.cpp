// clang-format off
#include "direct.hpp"
#include "solve.cpp"
#include "split.cpp"
#include <random>
// clang-format on
void solve_open(View U, View D) { solve(U, D, false, false); }
static Matrices delta(Splits &q, const Matrices &x, int y) {
  auto hi = q.paths.spaces(y + 1);
  auto r = zeros(hi, 1);
  for (auto &[w, z] : x)
    if (z.any())
      for (auto &l : targets(w))
        if (hi.count(l))
          q.apply(w, l, z, r.at(l), false);
  return r;
}
struct Count {
  long long columns = 0, entries = 0, active = 0;
  void test(Matrices x, const Matrices &y, int sign0) {
    assert(x.size() == y.size());
    ++columns;
    bool live = false;
    for (auto &[w, z] : x) {
      entries += z.m;
      live |= z.any();
      z.view().plus(y.at(w), sign0);
      assert(!z.any());
    }
    active += live;
  }
  void print(const char *what) {
    printf("%s columns %lld entries %lld active %lld\n", what, columns, entries,
           active);
  }
};
template <typename Fn> void each(Paths &s, int y, int plus, int seed, Fn step) {
  if (!size_of(s.spaces(y)))
    return;
  auto X = zeros(s.spaces(y), 1);
  if (plus) {
    mt19937 rng(seed);
    for (auto &[w, M] : X)
      for (int i = 0; i < M.m; ++i)
        M[i][0] = centre(rng() % P);
    step(X);
  } else {
    for (auto &[w, M] : X)
      for (int i = 0; i < M.m; ++i) {
        M[i][0] = 1;
        step(X);
        M[i][0] = 0;
      }
  }
}
int main() {
  setvbuf(stdout, nullptr, _IOLBF, 0);
  read_tables("table");
  frame_cap = 96ull << 20;
  for (int plus = 0; plus <= 2; plus++) {
    Count base, first, dotted, second;
    long long all = 0;
    for (int b = 0; b < 2; b++) {
      Paths s(Shape{(char)(4 + plus), 4, 4}, b),
          v(Shape{(char)(3 + plus), 3, 3, 2}, b),
          t(Shape{(char)(2 + plus), 2, 2, 2, 2}, b);
      Splits q(s), r(v), u(t);
      ifstream m0("casimir"), m1("casimir"), m2("casimir"), m3("casimir");
      Fan a(s, v, m0);
      FullTriangle f(s, v, m1, erase_three(s.t)),
          g(v, t, m2, Shape{(char)(2 + plus), 2, 2, 2});
      Direct B(s, t, m3);
      for (int y = 3; y <= (plus ? 10 : 12); y++) {
        each(s, y, plus, 13012 + y, [&](const Matrices &x) {
          auto z = a.run(x, y);
          base.test(z, f.run(x, y), -1);
          auto dx = delta(q, x, y);
          first.test(delta(r, z, y), f.run(dx, y + 1), 1);
          auto d = delta(u, B.run(x, y), y - 1), e = B.run(dx, y + 1);
          auto F = g.run(z, y);
          bool h = false, m = false, k = false;
          for (auto &[w, A] : d) {
            h |= A.any();
            m |= e.at(w).any();
            k |= F.at(w).any();
            A.view().plus(e.at(w));
          }
          all += h && m && k;
          second.test(std::move(d), F, 1);
        });
        if (y <= 11 + plus)
          each(v, y, plus, 944 + y, [&](const Matrices &x) {
            dotted.test(delta(u, g.run(x, y), y), g.run(delta(r, x, y), y + 1),
                        1);
          });
        printf("step %d %d %d %.3f\n", plus, b, y, now());
      }
    }
    printf("checked %d %d active together %lld\n", unitary, plus, all);
    base.print("undotted");
    first.print("first_Ward");
    dotted.print("dotted_Ward");
    second.print("second_Ward");
    assert(all > 0);
    if (!plus) {
      assert(base.columns == (unitary == 3 ? 1072 : 3920));
      assert(dotted.columns == (unitary == 3 ? 2376 : 6410));
    }
  }
}
