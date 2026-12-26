#include "projection.hpp"

#include "append.hpp"

#include "planes.hpp"

Mat genuine(const Space &x, const Space &y, const Space &z) {
  auto incoming = action(x, y, SPLIT);
  auto outgoing = action(y, z, SPLIT);
  auto rows = allsymbols(y);
  cout << "before " << serial(y.t) << " " << x.n << " " << y.n << " " << z.n
       << " rows " << rows.m << endl;
  assert(!mm(rows, incoming).any());
  Factor f{Mat(outgoing)};
  auto ker = f.kernel();
  assert(!mm(outgoing, ker).any());
  Factor u{Mat(incoming)};
  Vec piv(u.rows.begin(), u.rows.begin() + u.r);
  Mat rem = select_rows(ker, piv);
  Factor v{std::move(rem)};
  assert(v.r == u.r);

  // Eliminate the pivot coordinates by modified kernel combinations.
  auto w = v.kernel();
  auto reps = mm(ker, w);
  assert(!select_rows(reps, piv).any());
  auto read = mm(rows, reps);
  auto o = Factor(Mat(read));
  auto lift = mm(reps, o.kernel());
  cout << "sym " << serial(y.t) << " " << u.r << " " << f.r << " " << reps.n
       << " " << o.r << " " << lift.n << endl;
  assert(!mm(rows, lift).any());
  return lift;
}

Mat coordinates(const Space &x, const Space &y, const Space &z,
                const Mat &extra) {
  auto in = action(x, y, SPLIT), out = action(y, z, SPLIT);
  auto A = genuine(x, y, z);
  assert(A.n == 1);
  assert(!mm(out, extra).any());
  auto T = hcat(in, A);
  auto coeff = solve(T, extra);
  return Mat(coeff.row(in.n, 1));
}

int main(int argc, char **argv) {
  assert(argc == 3);
  P = atoi(argv[2]);
  readin(argv[1]);
  assert(sp);
  for (auto &[i, v] : last)
    for (auto &t : v)
      if (t[0] >= 10)
        admissible[i].push_back(t);
  auto t = shape("EDBBB"), u = shape("EBBBB"), v = shape("DCBBB");
  auto x = ideal(t, 13), y = ideal(t, 14), z = ideal(t, 15);
  auto a = ideal(u, 11), b = ideal(u, 12), c = ideal(u, 13);
  auto X = genuine(x, y, z), W = genuine(a, b, c);
  assert(X.n == 2 && W.n == 1);
  auto U = cup(b, y, W);
  assert(!mm(action(y, z, SPLIT), U).any());
  auto T = action(x, y, SPLIT);
  auto co = solve(hcat(T, X), U);
  Mat mixed(co.row(T.n, 2));
  assert(mixed.any());
  dump("mixed", mixed);
  auto Y = hcat(X, U);
  vector<Mat> rows;
  for (auto &w : {u, v, shape("ECBBA")}) {
    Space h(w, 11), k(w, 12), l(w, 13);
    auto D = remove_pair(y, k);
    auto F = mm(D, Y);
    auto p = coordinates(h, k, l, F);
    auto r = remove_pair(z, l);
    assert(mm(action(k, l, SPLIT), D).buf == mm(r, action(y, z, SPLIT)).buf);
    cout << "image " << serial(w) << " " << int(p[0][0]) << " " << int(p[0][1])
         << " " << int(p[0][2]) << endl;
    rows.push_back(p);
  }
  auto test = rowStack(rows, 3);
  cout << "multiple " << int(mixed[0][0]) << " " << int(mixed[1][0]) << " rank "
       << rankOf(test) << endl;
  assert(rankOf(test) == 1 && Mat(test.col(2, 1)).any());
  same(mm(test.col(0, 2), mixed), test.col(2, 1));
}
