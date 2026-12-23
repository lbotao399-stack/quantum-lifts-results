#include "hook.hpp"
Shape B0 = shape("DCCB"), C0 = shape("CBBBB");
void save(const string &name, const Mat &z) {
  dump(name, z);
  cout << "file " << name << " " << z.m << " " << z.n << " " << rankOf(z)
       << endl;
}
#include "routes.hpp"
int main(int argc, char **argv) {
  assert(argc == 4);
  start(argv);
  auto R = ideal(C0, 10), F = ideal(C0, 11), D = ideal(C0, 9);
  auto r = action(R, F, SPLIT), a = action(D, R, SPLIT);
  auto Z = symbols(R, 8);
  auto H = Factor(Mat(r)).kernel();
  auto J = Factor(mm(Z, H)).kernel();
  cout << "primitive C " << H.n - rankOf(a) << " " << J.n - rankOf(a) << endl;
  Shape t = shape(argv[3]),
        v = t == shape("FCCB") ? shape("EBBBB") : shape("DCBBB");
  auto Y = ideal(v, 12), Y1 = ideal(v, 13), Y0 = ideal(v, 11);
  auto E = ideal(t, 13), W = ideal(t, 12);
  Mat d2(E.n, 1), Ypull, inputs;

  if (sp) {
    auto target = additional(a, mm(H, J));
    assert(target.n == 1);
    save("source", target);
    save("incoming", a);
    Ypull = cup(R, Y, target);
    assert(!mm(action(Y, Y1, SPLIT), Ypull).any());
  } else {
    auto P9 = ideal(shape("CCC"), 9), P8 = ideal(shape("CCC"), 8);
    auto top = additional(action(P8, P9, SPLIT), eye(P9.n));
    assert(top.n == 1);
    auto I = ideal(B0, 11), G = ideal(B0, 10), I1 = ideal(B0, 12);
    auto d = cup(P9, I, top, true);
    assert(!mm(action(I, I1, SPLIT), d).any());
    assert(additional(action(G, I, SPLIT), d).n == 1);
    auto q = mm(action(I, F, FIRST), d);
    assert(!q.any());
    auto A = Space(B0, 10), A1 = Space(B0, 11);
    auto M = action(A, A1, SPLIT);
    cout << "source section " << rankOf(M) << endl;
    auto U0 = Space(shape("CCC"), 8), U1 = Space(shape("CCC"), 9);
    auto u = solve(action(U0, U1, SPLIT), insub(P9, U1, top));
    auto x = scale(hook(U0, A, u, shape("CCCA")), -1);
    same(mm(M, x), insub(I, A1, d));
    d2 = cup(I, E, d);
    assert(d2.any());
    auto lhs = mm(action(E, Y1, FIRST), d2);
    Ypull = intermediate(A, I, x, d, Y, t);
    same(mm(action(Y, Y1, SPLIT), Ypull), scale(Mat(lhs), -1));
    cout << "joint checked " << now() << endl;
    auto stable = randomKer(M, 16);
    auto b = Space(t, 12);
    cout << "begin cup " << now() << " " << resident() << endl;
    auto ret = cup(A, b, hcat(x, stable));
    cout << "cup computed " << now() << " " << resident() << endl;
    inputs = readsym(b, ret, "raw-labels");
    save("X", inputs);
    save("low", readsym(A, hcat(x, stable), "low-labels"));
  }
  auto split = action(Y0, Y, SPLIT);
  auto ZY = ann(split);
  assert(!mm(ZY, split).any());
  cout << "split " << split.m << " " << split.n << " " << ZY.m << endl;
  split = Mat();
  auto dz = mm(ZY, Ypull);
  mark("target", dz);
  save("L", dz);
  assert(!sp || dz.any());

  Mat u = mm(ZY, action(W, Y, FIRST));
  cout << "interaction done " << now() << " " << resident() << endl;
  Mat q0 = action(W, E, SPLIT);
  Factor B(tr(q0));
  cout << "kernel " << B.r << " cpu " << now() << " rss " << resident() << endl;
  Mat seed(W.n - B.r, 70);
  mt19937 rng(491);
  for (auto &b : seed.buf)
    b = centre(rng() % P);
  for (int j = 0; j < seed.m; j++)
    seed[j][0] = 0;
  Mat tar(E.n, seed.n);
  tar.col(0, 1).assign(d2);
  Mat x = B.dual(seed, select_rows(tar, B.cols));
  same(mm(q0, x), tar);
  auto S = readsym(W, x, "labels"), T = mm(u, x);
  save("A", S);
  save("Q", T);
}
