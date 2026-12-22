// One hook and the projection of the first drop with a spectator hook.
#include "exchange.hpp"
Mat drop(const Part &t, int p, vector<string> sources) {
  auto &g = readplane(t, p);
  Mat M(g.h(), 0);
  for (const string &tag : sources) {
    auto s = part(tag);
    int k = degree(t) - degree(s) - 1;
    auto &a = readplane(s, p - 2);
    assert(a.h() == 1 && hook(s, t, 1).n() == 1);
    auto x = unpack(a.w, a.R);
    auto r = Loop(s, k, 1, 0, x).get(t);
    assert(r.size() == 1);
    auto &z = r[0];
    assert(actop(t, z, 2).empty());
    zeroOperator(actop(t, z, 0), t);
    M = hcat(M, mm(g.L, pack(g.w, z, 1)));
  }
  Factor q{Mat(M)};
  assert(q.r == M.n);
  q.rows.resize(q.r);
  auto u = select_rows(M, q.rows);
  assert(mm(u, invert(Mat(u))).view().isId());
  cout << "drop " << P << " " << serial(t) << " " << M.m << " " << M.n
       << " rank " << q.r << " rows";
  for (int i : q.rows)
    cout << " " << i;
  cout << " entries";
  for (int a : u.buf)
    cout << " " << a;
  cout << endl;
  return M;
}
int main(int argc, char **argv) {
  assert(argc == 3);
  input(argv[1]);
  directory = argv[2];
  readloop();
  auto t = part("GFD");
  auto s = part("ECC");
  auto u = part("EED");
  assert(!readplane(t, 2).h());
  auto a = drop(t, 3, {"EDC", "FCC", "GDC"});
  auto b = drop(u, 2, {"ECC"});
  assert(a.m == 19 && b.m == 4);
  auto v = listChannels(s, t, 2);
  auto B = flip(s, t, 2, 2);
  assert(B.n == 5 && mm(B, B).view().isId());
  auto L = eye(B.n);
  L.view().plus(B, -1);
  assert(Factor(Mat(L)).r == 3);
  int count = 0;
  for (int r = 0; r < B.n; r++) {
    if (v[r].u != u)
      continue;
    count++;
    assert(L.row(r, 1).any());
    cout << "spectator " << P << " " << serial(u);
    for (int j = 0; j < L.n; j++)
      cout << " " << int(L[r][j]);
    cout << endl;
  }
  assert(count == 1);
}
