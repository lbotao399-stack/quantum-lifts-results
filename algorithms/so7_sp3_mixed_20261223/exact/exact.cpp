// Insert low-degree cochains in the two simultaneous mixed channels.
#include "hook.hpp"
#include "on.hpp"
#include "routes.hpp"
#include "variation.hpp"
#include "reduced.hpp"
void low() {
  Shape C = shape("CCC");
  auto P = ideal(C, 9), P0 = ideal(C, 8);
  auto top = additional(action(P0, P, SPLIT), eye(P.n));
  assert(top.n == 1);
  for (auto base : {"CCCB", "DCCA", "ECC"}) {
    auto s = shape(base);
    auto a = ideal(s, 10), c = ideal(s, 11);
    auto l = cup(P, c, top);
    auto f = action(a, c, SPLIT);
    auto x = solve(f, l);
    qdump(string("low-") + base, x);
  }
  for (auto base : {"EDC", "FCC", "DCCB"}) {
    auto t = shape(base);
    auto a = ideal(t, 10), c = ideal(t, 11);
    Mat L(c.n, 0);
    for (auto &m : back(t, 2, true))
      if (inside(C, m))
        L = hcat(L, hook(P, c, top, m));
    if (horizontal(C, t))
      L = hcat(L, deriv3(P, c, top));
    auto f = action(a, c, SPLIT);
    Factor F{Mat(f)};
    Vec rows(F.rows.begin(), F.rows.begin() + F.r);
    auto shortf = select_rows(f, rows);
    auto R = solve(shortf, select_rows(L, rows));
    Mat delta = mm(f, R);
    delta.view().plus(L, -1);
    auto k = Factor(Mat(delta)).kernel();
    auto G = mm(R, k);
    same(mm(f, G), mm(L, k));
    assert(G.n == 1);
    qdump(string("low-") + base, G);
    qdump(string("weights-") + base, k);
  }
}
void weighted() {
  auto C = shape("CCC"), t = shape("DCCB");
  auto P = ideal(C, 9), P0 = ideal(C, 8), U = Space(C, 8), U1 = Space(C, 9);
  auto top = additional(action(P0, P, SPLIT), eye(P.n));
  assert(top.n == 1);
  auto u = solve(action(U, U1, SPLIT), insub(P, U1, top));
  auto A = Space(t, 10), I = ideal(t, 11);
  auto x = scale(hook(U, A, u, shape("CCCA")), -1);
  auto d = cup(P, I, top, true);
  qdump("xt", x);
  qdump("low-X", readsym(A, x, "low-labels"));
  qdump("d", d);
  for (auto tag : {"FCCB", "EDCB"}) {
    auto T = shape(tag),
         v = T == shape("EDCB") ? shape("DCBBB") : shape("EBBBB");
    auto Y = ideal(v, 12);
    auto z = intermediate(A, I, x, d, Y, T);
    qdump(string("weighted-") + tag, z);
  }
}
void synergy() {
  auto C = shape("CCC"), m = shape("CCCA"), t = shape("DCCB");
  for (auto tag : {"FCCB", "EDCB"}) {
    auto T = shape(tag),
         v = T == shape("EDCB") ? shape("DCBBB") : shape("EBBBB");
    string file = tag;
    auto P = ideal(C, 9), P0 = ideal(C, 8), I = ideal(t, 11), W = ideal(T, 12),
         E = ideal(T, 13), Y = ideal(v, 12);
    auto top = additional(action(P0, P, SPLIT), eye(P.n));
    assert(top.n == 1);
    auto d = cup(P, I, top, true);
    Mat R(W.n, 1), cols(W.n, 0);
    map<Step, Q> path = hookFirst(C, m, t, T);
    for (auto base : {"CCCB", "DCCA", "ECC"}) {
      auto s = shape(base);
      auto a = ideal(s, 10);
      auto x = qload(string("low-") + base);
      for (auto &u : back(T, 2, true))
        if (inside(s, u) && degree(u) == 12) {
          auto z = hook(a, W, x, u);
          auto h = path[{s, u}];
          if (h)
            R.view().plus(z, -h);
          cout << "hook " << base << " " << serial(u) << " " << h << " "
               << cols.n << " cpu " << now() << " rss " << resident() << endl;
          cols = hcat(cols, z);
        }
      if (file == "FCCB" && horizontal(s, T)) {
        auto z = deriv3(a, W, x);
        cout << "derivation " << base << " " << cols.n << " cpu " << now()
             << " rss " << resident() << endl;
        cols = hcat(cols, z);
      }
    }
    qdump(file + ".r", R);
    for (auto base : (file == "FCCB" ? vector<string>{"DCCB", "FCC"}
                                     : vector<string>{"EDC"})) {
      auto a = ideal(shape(base), 10);
      auto x = qload("low-" + base);
      auto z = cup(a, W, x);
      cout << "product " << base << " " << cols.n << " cpu " << now() << " rss "
           << resident() << endl;
      cols = hcat(cols, z);
    }
    qdump(file + ".cols", cols);
    auto rhs = cup(I, E, d);
    auto diff = on(W, E, SPLIT, hcat(R, cols));
    qdump(file + ".boundary", diff);
    same(diff.col(0, 1), rhs);
    auto k = Factor(Mat(diff.col(1, cols.n))).kernel();
    qdump(file + ".ker", k);
    assert(k.n > 0);
    auto cyc = mm(cols, k);
    qdump(file + ".cycle", cyc);
    auto z = hcat(R, cyc);
    auto q = on(W, Y, FIRST, z);
    qdump(file + ".first", q);
    auto S = readsym(W, z, file + ".labels");
    qdump(file + ".traces", S);
  }
}
void symplectic() {
  auto c = shape("FCC"), s = shape("EBBB");
  auto W = ideal(c, 10), D = ideal(c, 11), Z = ideal(s, 10), A = ideal(s, 9);
  auto f = action(W, D, SPLIT), g = action(W, Z, FIRST);
  auto l = ann(action(A, Z, SPLIT));
  auto H = prime::Factor(reduced(f)).kernel();
  auto M = prime::mm(reduced(l), prime::mm(reduced(g), H));
  prime::Factor pivot(std::move(M));
  assert(pivot.r == 1);
  auto F = prime::Factor(reduced(f));
  int index = F.free[pivot.cols[0]];
  auto h = scale(solve(f, f.col(index, 1)), -1);
  h[index][0] += 1;
  assert(!mm(f, h).any() && mm(l, mm(g, h)).any());
  qdump("h", h);
  auto b = shape("CBBBB");
  auto R = ideal(b, 10), E = ideal(b, 11), U = ideal(b, 9);
  auto L = action(U, R, SPLIT);
  auto z = readsym(R, eye(R.n), "initial");
  auto J = Factor(vstack(action(R, E, SPLIT), z)).kernel();
  auto a = additional(L, J);
  assert(a.n == 1);
  qdump("source", a);
  for (auto t : {"FCCB", "EDCB"}) {
    string file = t;
    auto T = shape(t), v = T == shape("EDCB") ? shape("DCBBB") : shape("EBBBB");
    auto B = ideal(T, 12), E = ideal(T, 13), Y = ideal(v, 12);
    qdump(file + ".incoming", cup(R, Y, a));
    Mat X(B.n, 1);
    int weights[] = {8, 9, 4, 3, -6};
    for (int i = 0; i < 5; i++) {
      auto y = varyFixed(W, B, h, shape("ECC"), i);
      X.view().plus(y, weights[i]);
      qdump(file + ".term" + to_string(i), y);
    }
    qdump(file + ".cycle", X);
    auto test = on(B, E, SPLIT, X);
    assert(!test.any());
    qdump(file + ".first", on(B, Y, FIRST, X));
    qdump(file + ".traces", readsym(B, X, file + ".labels"));
  }
}

int main(int argc, char **argv) {
  assert(argc == 3);
  start(argv);
  string task = argv[2];
  if (task == "incidence") {
    for (auto tag : {"EBBBB", "DCBBB"}) {
      auto t = shape(tag);
      auto a = ideal(t, 11), b = ideal(t, 12);
      qdump(string(tag) + "-11.dat", action(a, b, SPLIT));
    }
  } else if (task == "low") {
    assert(!sp);
    low();
  } else if (task == "weighted") {
    assert(!sp);
    weighted();
  } else if (task == "synergy") {
    assert(!sp);
    synergy();
  } else if (task == "symplectic") {
    assert(sp);
    symplectic();
  } else
    assert(false);
}
