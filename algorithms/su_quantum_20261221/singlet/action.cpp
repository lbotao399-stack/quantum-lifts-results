#include "dotted.hpp"
#include "contact.hpp"

static Mat load(string name) {
  ifstream f(name, ios::binary);
  int m = 0, n = 0;
  f.read((char *)&m, 4);
  f.read((char *)&n, 4);
  assert(f && m >= 0 && n > 0);
  Mat a(m, n);
  f.read((char *)a[0], a.size());
  assert(f);
  return a;
}
static Mat apply0(Splits &q, View X, int y) {
  auto M = scatter(X, q.paths.spaces(y));
  auto V = zeros(q.paths.spaces(y + 1), X.n);
  for (auto &[w, T] : M)
    for (auto &l : targets(w))
      if (V.count(l))
        q.apply(w, l, T, V.at(l), false);
  return gather(V);
}
int rk(View a) { return Factor(Mat(a)).r; }
int main(int argc, char **argv) {
  setvbuf(stdout, nullptr, _IOLBF, 0);
  assert(argc == 3);
  read_tables(argv[1]);
  ifstream cas(argv[2]);
  Paths S(Shape(3, 3) + Shape(3, 2), 0), R(Shape(7, 2), 0);
  Mat K = load("K"), V = load("P"), E = load("E"), T = load("T"),
      C = load("marked");
  Fan j(S, R, cas);
  Splits p(R), q(S);
  auto B = dense(p, R.spaces(8), R.spaces(9));
  auto A = dense(p, R.spaces(9), R.spaces(10));
  Mat allowed = hcat(hcat(B, T), C);
  Mat D = mm(A, allowed);
  int b = rk(allowed), d = rk(D);
  assert(b == 1192 && d == 234 && rk(B) == 958 && rk(A) == 522 &&
         !mm(A, B).any());
  printf("allow %d, out %d\n", b, d);
  assert(K.m == 37060 && K.n == 9 && rk(E) == 9);
  Mat test = apply0(q, K, 9);
  test.view().plus(mm(V, E), -1);
  assert(!test.any());
  Mat X(K.m, 1);
  int z = 11;
  for (auto &c : X.buf) {
    z = mod(z * 43 + 574);
    c = centre(z);
  }
  Mat Y = apply0(q, X, 9);
  Mat a = gather(j.run(scatter(X, S.spaces(9)), 9));
  Mat x = mm(A, a);
  Mat u = gather(j.run(scatter(Y, S.spaces(10)), 10));
  int any = u.any();
  printf("sample %.1f target entries %d %d\n", now(), int(x.any()), any);
  u.view().plus(x);
  int hits =
      count_if(u.buf.begin(), u.buf.end(), [](auto v) { return v != 0; });
  printf("anticommutator errors %d at %.1f\n", hits, now());
  if (hits)
    return 1;
  assert(any);
  Mat Q(A.n, K.n);
  for (int i = 0; i < K.n; i++) {
    auto m = K.col(i, 1);
    Mat U = gather(j.run(scatter(m, S.spaces(9)), 9));
    Q.col(i, 1).assign(U);
    Mat x = mm(A, U);
    x.view().plus(gather(j.run(scatter(mm(V, E.col(i, 1)), S.spaces(10)), 10)));
    assert(!x.any());
    printf(
        "residue %d out increment %d total increment %d time %.1f peak %ld\n",
        i, rk(hcat(D, mm(A, U))) - d, rk(hcat(allowed, U)) - b, now(),
        resident());
  }
  save("image", Q);
  assert(rk(hcat(D, mm(A, Q))) == d && rk(hcat(allowed, Q)) == b + 1);
  printf("ranks %d %d\n", rk(hcat(D, mm(A, Q))) - d, rk(hcat(allowed, Q)) - b);
}
