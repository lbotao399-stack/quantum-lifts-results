#include "fan.hpp"
#include <iostream>
int main(int argc, char **argv) {
  assert(argc >= 5 && argc % 2 == 1);
  read_tables(argv[1]);
  for (int k = 3; k < argc; k += 2) {
    Shape s = argv[k], t = argv[k + 1];
    for (auto &x : s)
      x -= 64;
    for (auto &x : t)
      x -= 64;
    int y = degree(t);
    assert(degree(s) == y + 1);
    Paths a(s, 0), b(t, 0);
    Splits I(a), O(b);
    auto input = a.spaces(y), output = b.spaces(y);
    ifstream file(argv[2]);
    Fan J(a, b, file);
    auto B = dense(I, a.spaces(y - 1), input),
         D = dense(I, input, a.spaces(y + 1)),
         T = dense(O, b.spaces(y - 1), output);
    assert(!mm(D, B).any());
    Mat op(T.m, D.n);
    for (int j = 0; j < D.n; j++) {
      Mat v(D.n, 1);
      v[j][0] = 1;
      auto z = J.run(scatter(v, input), y);
      op.col(j, 1).assign(gather(z));
    }
    Mat left = tr(Factor(tr(T)).kernel());
    assert(!mm(left, T).any());
    Mat map = mm(left, op);
    assert(!mm(map, B).any());
    Mat right = Factor(Mat(D)).kernel();
    assert(!mm(D, right).any());
    Mat pair = mm(map, right);
    int r = Factor(Mat(B)).r, v = Factor(Mat(T)).r,
        w = Factor(hcat(T, mm(op, right))).r;
    assert(w - v == Factor(Mat(pair)).r);
    if (y == 8) {
      assert(D.n == 57 && r == 29 && D.n - right.n == 26 && right.n - r == 2);
      assert(T.m == 12 && v == 11 && w == 11);
    } else {
      assert(y == 10 && D.n == 649 && r == 504 && D.n - right.n == 144 &&
             right.n - r == 1);
      assert(T.m == 29 && v == 28 && w == 29);
      for (auto x : pair.buf)
        if (x) {
          assert(int(x) == (P == 251 ? -74 : -20));
          break;
        }
    }
    cout << P << " " << argv[k] << " -> " << argv[k + 1] << " n " << D.n
         << " incoming " << r << " outgoing " << D.n - right.n << " source "
         << right.n - r << " target " << T.m << " incoming " << v << " H "
         << left.m << " augmented " << w << " rank " << w - v << " first ";
    for (auto a : pair.buf)
      if (a) {
        cout << int(a);
        break;
      }
    cout << endl;
    flush_slots();
  }
}
