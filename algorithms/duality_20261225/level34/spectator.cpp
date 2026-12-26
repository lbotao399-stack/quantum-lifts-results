#include "exchange.hpp"
int main(int argc, char **argv) {
  input(argv[1]);
  directory = argv[2];
  readloop();
  auto s = part("ECC"), u = part("EED");
  auto &a = readplane(s, 0), &b = readplane(u, 2);
  assert(a.h() == 1 && hook(s, u, 1).n() == 1);
  auto z = Loop(s, 2, 1, 0, unpack(a.w, a.R)).get(u);
  assert(z.size() == 1 && actop(u, z[0], 2).empty());
  zeroOperator(actop(u, z[0], 0), u);
  Mat C = mm(b.L, pack(b.w, z[0], 1));
  assert(C.any());
  cout << "pivot " << P;
  for (int q : C.buf)
    cout << " " << q;
  cout << endl;
  for (int i = 3; i < argc; i++) {
    auto t = part(argv[i]);
    auto channels = listChannels(s, t, 2);
    auto M = flip(s, t, 2, 2);
    assert(mm(M, M).view().isId());
    Mat X = eye(M.n);
    X.view().plus(M, -1);
    Vec rr;
    for (int j = 0; j < M.n; j++)
      if (channels[j].u == u)
        rr.push_back(j);
    Mat R = select_rows(X, rr);
    cout << "spectator " << serial(t) << " " << M.n << " " << Factor(Mat(X)).r
         << " " << R.m << " " << Factor(Mat(R)).r << " rows";
    for (int a : R.buf)
      cout << " " << a;
    cout << endl;
  }
}
