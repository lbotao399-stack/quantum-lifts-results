// The single physical outgoing at FCCB. Do this before multiplying by L.
#include "append.hpp"
#include "on.hpp"
#include "planes.hpp"

int main(int argc, char **argv) {
  assert(argc == 2);
  start(argv);
  assert(!sp);
  auto s = shape("FCCB"), t = shape("EBBBB");
  auto I = ideal(s, 13), R = ideal(t, 12), F = ideal(t, 13);
  auto U = Space(t, 12), V = Space(t, 13);
  // x was built in the frame with first colour row at least eight.
  for (auto &[y, v] : last)
    erase_if(v, [](const Shape &p) { return p[0] < 8; });
  auto K = Space(s, 12);
  auto x = qload("pre"), d = qload("unit");
  assert(x.m == K.n && d.m == I.n);
  // No recoupling. The default first coefficient removes the first three
  // flavour boxes and adds the horizontal dotted pair, via EBBB.
  auto z = on(K, U, FIRST, x), q = on(I, F, FIRST, d);
  auto A = action(U, V, SPLIT), L = allsymbols(U);
  auto r = action(R, F, SPLIT);
  same(mm(A, z), scale(insub(F, V, q), -1));
  // A unit minor on ALL the rows gives a lower bound for the
  // commuting test restricted to the rational kernel of A.
  auto B = vstack(A, L);
  cout << "universal " << B.n << " " << A.m << " " << L.m << " " << rankOf(B)
       << endl;
  assert(L.m == 4 && rankOf(B) == B.m);
  auto M = vstack(r, mm(L, insub(R, U, eye(R.n))));
  auto rhs = vstack(scale(Mat(q), -1), mm(L, z));
  auto c = solve(M, rhs);
  same(mm(r, c), scale(Mat(q), -1));
  same(mm(L, insub(R, U, c)), mm(L, z));
  cout << "first " << M.n << " " << r.m << " " << L.m << " " << rankOf(M)
       << " residual 0" << endl;
}
