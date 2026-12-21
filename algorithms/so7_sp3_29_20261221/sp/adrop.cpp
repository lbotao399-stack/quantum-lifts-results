#include "hterms.hpp"
Mat attach(const Shape &r, const Shape &v, const Steps &order, int x0, int y0,
           int x1, int y1) {
  int m = basis(r, {order.front(), 0}).n;
  auto visit = [&](auto &&self, const Shape &a, int i, int j, int M) -> Mat {
    if (abs(M) > j)
      return {};
    if (!i) {
      auto &H = calculate(r, order.front(), a, j);
      int expected = opens(r) - legs(r) - (opens(a) - opens(r));
      if (H.n)
        assert(M == expected);
      return Mat(H);
    }
    State t{order[i], j};
    Mat res;
    int k = degree(order[i]) - degree(order[i - 1]);
    for (auto [g, z, q] : term[k][i == 1 ? x0 : x1][i == 1 ? y0 : y1]) {
      if (!multiplicity(a, g))
        continue;
      auto &ex = expose(a, t, g);
      auto b = remove_one(a, g);
      int prev = M - (J(g) - z);
      for (auto &[state, F] : ex) {
        if (state.s != order[i - 1] || abs(prev) > state.j)
          continue;
        int c = centre(q * cgout[state.j][J(g)][j][j - M][z] *
                       sign(odd(g) * after(a, g)));
        if (!c)
          continue;
        auto X = self(self, b, i - 1, state.j, prev);
        if (!X.n)
          continue;
        if (!res.n)
          res = Mat(basis(a, t).n, m);
        if (F.D.m)
          addmul(res, F.D, X, c);
        else
          res.row(F.p, F.n).plus(X, c);
      }
    }
    return res;
  };
  return visit(visit, v, 2, 0, 0);
}
int rankof(View X) { return Factor(Mat(X)).r; }
void run(Part u) {
  auto T = expand(u, 1, "part", "-raw");
  auto Q = expand(u, 1, "part");
  directory = "part2-raw";
  Plane B;
  B.read(u, 1);
  auto delta = File(fname(u, 1, "delta"), false).matrix();
  auto db = File(fname(u, 0, "delta"), false).matrix();
  directory = "part2";
  Plane C;
  C.read(u, 1);
  directory = "part1-raw";
  Plane A;
  A.read(u, 2);
  File f("trial" + serial(u), false);
  assert(f.integer() == P);
  vector<Mat> all(4);
  for (auto &M : all)
    M = Mat(B.h(), 0);
  while (f.integer()) {
    auto s = f.shape();
    int j = f.integer();
    auto lift = f.matrix();
    directory = "part1";
    Plane S;
    S.read(s, 1);
    if (filesystem::exists("part2-raw/" + serial(s) + "-0.base")) {
      auto L = expand(s, 0, "part", "-raw");
      directory = "part1-raw";
      Plane E;
      E.read(s, 1);
      assert(!mm(L, mm(E.L, S.R)).any());
    }
    auto &g = hook(s, u, 1);
    vector<Mat> R(3);
    for (auto &k : R)
      k = Mat(B.n(), S.h());
    for (int a = 0; a < int(g.u.size()); a++)
      if (int(g.E[a][j])) {
        auto w = g.u[a];
        for (auto sizes : {Shape{1, 2}, Shape{2, 1}})
          for (auto &[order, h] : hterms(s, w, u, sizes)) {
            int z = centre(g.E[a][j] * h);
            if (!z)
              continue;
            for (auto &[raw, pos] : S.w) {
              auto X = S.R.row(pos.x, pos.n);
              if (!X.any())
                continue;
              Shape r = raw;
              for (auto &i : r)
                i = code1[int(i)];
              assert(opens(r) == 5 && legs(r) == 1);
              for (auto &[v, q] : B.w) {
                assert(opens(v) == 10 && legs(v) == 1);
                auto add = [&](int id, int x0, int y0, int x1, int y1,
                               int scale) {
                  auto U = attach(r, v, order, x0, y0, x1, y1);
                  if (U.n)
                    addmul(R[id].row(q.x, q.n), U, X, centre(z * scale));
                };
                add(0, 0, 1, 1, 3, 2);
                add(1, 0, 1, 1, 1, -2);
                for (int i = 0; i < 4; i++)
                  add(2, 1, i, 3 - i, 1, -sign(i + i / 2));
              }
            }
          }
      }
    for (int id = 0; id < 3; id++)
      all[id] = hcat(all[id], mm(B.L, R[id]));
    all[3] = hcat(all[3], mm(T, mm(A.L, lift)));
  }
  Mat V(B.h(), all[0].n);
  Mat R(delta.m * V.n, 4);
  cout << "drop " << serial(u) << " n " << V.n << " ranks";
  for (int i = 0; i < 4; i++) {
    V.view().plus(all[i], 1);
    auto M = mm(delta, all[i]);
    cout << " " << rankof(all[i]) << "/" << rankof(M);
    for (int j = 0; j < int(M.size()); j++)
      R[j][i] = M.buf[j];
  }
  auto relations = Factor(std::move(R)).kernel();
  cout << " kernel";
  for (int j = 0; j < relations.n; j++) {
    cout << " [";
    for (int i = 0; i < 4; i++)
      cout << " " << int(relations[i][j]);
    cout << "]";
  }
  auto U = mm(C.L, mm(B.R, V));
  int p0 = 0;
  File rep("trial" + serial(u), false);
  assert(rep.integer() == P);
  while (rep.integer()) {
    auto s = rep.shape();
    int j = rep.integer();
    auto lift = rep.matrix();
    auto &g = hook(s, u, 1);
    if (rankof(hcat(Q, U.col(p0, lift.n))) > rankof(Q)) {
      cout << " detect " << serial(s) << " " << j << " ";
      for (int a = 0; a < int(g.u.size()); a++)
        if (g.D[j][a])
          cout << serial(g.u[a]) << "=" << int(g.D[j][a]) << " ";
    }
    p0 += lift.n;
  }
  cout << " failure " << rankof(mm(delta, V)) << " cross " << rankof(Q)
       << " raw " << rankof(db) << " joint " << rankof(hcat(Q, U)) << " rows "
       << Q.m << endl;
}
int main(int argc, char **argv) {
  readall();
  ncuts = 4;
  for (int i = 1; i < argc; i++)
    run(part(argv[i]));
}
