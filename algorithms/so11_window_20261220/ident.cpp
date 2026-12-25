#include "insert.hpp"
int test(int k, int q) {
  Poly u{{"", eye(1)}};
  Part v(1, char(k));
  v += Part(q, 1);
  State t{v, 0};
  int d = k + q;
  auto eval = [&](int i) {
    Loop op("", k, q, i, u);
    auto out = op.get(v);
    assert(out.size() == 1);
    return std::move(out.front());
  };
  auto f = eval(0);
  auto as = [](const Poly &x) {
    Words w;
    int r = 0;
    for (auto &[k, m] : x) {
      w[k] = {r, m.m};
      r += m.m;
    }
    return w;
  };
  auto act = [&](const Poly &x, int op) {
    auto p = as(x);
    auto r = shadow(t, p, op);
    auto y = mm(assemble(t, p, r, op), pack(p, x, 1));
    return unpack(r, y);
  };
  auto eq = [](Poly x, const Poly &y, int a, string name) {
    polyadd(x, y, a);
    compact(x);
    if (x.empty())
      return;
    for (auto &[w, v] : x) {
      cerr << "residual " << name << " " << disp(w) << " " << v.m;
      for (auto a : v.buf)
        cerr << " " << int(a);
      cerr << endl;
    }
    abort();
  };
  auto zero = [&](const Poly &x, int op) {
    eq(act(x, op), {}, 1, to_string(op));
  };
  cout << "hook " << k << " " << q << " transgression " << f.size() << flush;
  assert(!f.empty());
  zero(f, 0);
  zero(f, 2);
  zero(f, 3);
  if (!q) {
    Poly z{{Shape(1, char(k * 6 + 5)), eye(1)}};
    eq(act(z, 0), f, -1, "scalar");
  }
  Poly prev = f;
  for (int n = 1; n <= k; n++) {
    auto x = eval(n);
    cout << " " << x.size() << flush;
    zero(x, 1);
    zero(x, 2);
    eq(act(x, 3), n == 1 ? prev : act(prev, 0), -1, "U");
    prev = std::move(x);
  }
  zero(prev, 0);
  cout << " passed" << endl;
  clear_frames();
  return 0;
}
int main(int argc, char **argv) {
  input(argv[1]);
  readloop();
  for (int d = 2; d <= 7; d++)
    for (int k = 2; k <= d; k += 2)
      test(k, d - k);
}
