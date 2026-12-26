#include "hook.hpp"
#include "on.hpp"
#include "variation.hpp"
Vec ecs(const Space &b) {
  Vec rows;
  for (auto &[key, f] : b.places.at(Shape{2}))
    if (key.first.front() == shape("ECBB")) {
      assert(f.mix.size() == 1 && f.mix.front().second == 1);
      for (int i = 0; i < f.n; ++i)
        rows.push_back(i + f.mix.front().first);
    }
  return rows;
}
int main(int argc, char **argv) {
  start(argv);
  auto e = shape("ECC"), t = shape("FCCB"), m = shape("ECCA");
  auto E = ideal(e, 11), F = ideal(t, 13), A = ideal(t, 12), B = ideal(t, 14);
  auto D = additional(action(ideal(e, 10), E, SPLIT), eye(E.n));
  assert(D.n == 1);
  dump("low", D);
  auto J = hook(E, F, D, m);
  auto V = deriv3(E, F, D);
  auto z = V;
  z.view().plus(J, -centre(9 * inv(7)));
  auto in = action(A, F, SPLIT);
  auto out = action(F, B, SPLIT);
  assert(!mm(out, z).any());
  cout << "orthogonal " << rankOf(in) << " " << rankOf(hcat(in, z)) << " "
       << rankOf(out) << endl;
  auto rows = ecs(F);
  auto p = select_rows(in, rows);
  auto lift = solve(p, select_rows(z, rows));
  auto d = z;
  d.view().plus(mm(in, lift), -1);
  assert(!select_rows(d, rows).any());
  assert(rows.size() == 232 && rankOf(p) == 231 && rankOf(in) == 701 &&
         rankOf(hcat(in, d)) == 702);
  cout << "angular " << p.m << " " << rankOf(p) << " " << rankOf(hcat(in, d))
       << endl;
  dump("initial", z);
  dump("gauge", lift);
  dump("d", d);
  auto U = Space(e, 10), S = Space(e, 11);
  auto M = action(U, S, SPLIT), target = insub(E, S, D);
  cout << "low " << rankOf(M) << " " << rankOf(hcat(M, target)) << endl;
  auto X = solve(M, target);
  dump("U", X);
  Space T(t, 12), Y(t, 13);
  auto h = hook(U, T, X, m);
  auto v = deriv3(U, T, X);
  dump("VH", hcat(v, h));
  auto w = scale(Mat(v), -1);
  w.view().plus(h, centre(9 * inv(7)));
  w.view().plus(insub(A, T, lift), -1);
  dump("pre", w);
  dump("unit", d);
  auto test = on(T, Y, SPLIT, w);
  same(test, insub(F, Y, d));
  cout << "split " << test.m << " verified" << endl;
}
