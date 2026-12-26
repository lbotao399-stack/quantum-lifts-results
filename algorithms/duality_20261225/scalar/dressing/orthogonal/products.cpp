// At length sixteen test the products and total translations together.
#include "lower.hpp"

// Reinsert the old circle and contract the last (translated) slot.
map<Part, Poly> contract_hook(Part u, const Components &H) {
  map<Part, Poly> Z;
  for (auto &[key, Q] : H.closed) {
    auto &[s, l] = key;
    int k = degree(u) - degree(s) - 1;
    auto &v = hook(s, u, 1);
    for (int j = 0; j < int(v.u.size()); j++) {
      Part c = v.u[j];
      for (auto &[b, f] : split(c, u, 1, 1)) {
        if (!horizontal(s, b))
          continue;
        append(Z[b], Q, {s, 0}, {b, 0}, 6 * k + 5, centre(v.E[j][l] * f.first));
      }
    }
  }
  for (auto &[b, Y] : Z)
    compact(Y);
  return Z;
}

void test(Part u) {
  auto &b = readplane(u, 1);
  int rows = b.h();
  map<Key, int> layout;
  for (auto &[k, S] : parents_of(u, 1, 6))
    for (auto &s : S)
      if (filesystem::exists(fname(s, 0, "base"))) {
        auto &x = readplane(s, 0);
        for (int j = 0; j < hook(s, u, 1).n(); j++) {
          if (x.h())
            layout[{s, j}] = rows;
          rows += x.h();
        }
      }
  vector<Part> cases = {D,
                        part("FBBB"),
                        part("EBBBA"),
                        part("DBBBB"),
                        part("HBBB"),
                        part("GBBBA")};
  assert(b.h() == 16 && rows == 32 && layout.size() == 5);
  for (auto &[key, off] : layout)
    cout << "coefficient " << serial(key.first) << " " << key.second << " "
         << off << endl;
  int num = 0;
  for (auto &s : cases)
    num += hook(s, u, 1).n();
  int st = num;
  vector<Part> parents;
  for (auto t : {part("HBBBB"), part("IBBBA")})
    if (inside(t, u))
      parents.push_back(t);
  num += parents.size();
  Mat M(rows + num, 0);
  for (int i = 0; i < len(u); i++)
    for (int j = i + 1; j < len(u); j++) {
      auto w = u;
      w[i]--;
      w[j]--;
      if (!is_sorted(w.rbegin(), w.rend()))
        continue;
      while (!w.empty() && !w.back())
        w.pop_back();
      for (int r = 0; r <= len(w); r++) {
        if (r && width(w, r - 1) <= width(w, r))
          continue;
        auto t = w;
        if (r == len(w))
          t += char(0);
        t[r]++;
        cout << "t " << serial(t) << " " << serial(w) << " " << now() << " "
             << resident() << endl;
        auto &f = scalar(t, 2);
        if (!f.h)
          continue;
        Mat col(rows + num, f.h);
        auto C = changeSlot(t, w, u, f.term.at(6));
        testclass(u, 1, C);
        if (b.h())
          col.row(0, b.h()).assign(mm(b.L, pack(b.w, C.raw, f.h)));
        for (auto &[key, Y] : C.closed) {
          auto &[s, l] = key;
          auto &g = readplane(s, 0);
          if (g.h())
            col.row(layout.at(key), g.h()).assign(mm(g.L, pack(g.w, Y, f.h)));
        }
        auto H = changeSlot(t, w, u, f.term.at(16));
        int k0 = rows;
        for (auto &s : cases)
          for (int l = 0; l < hook(s, u, 1).n(); l++) {
            const auto &Z = H.closed[{s, l}];
            auto G = Z;
            if (degree(s) == 14)
              G = differentiate(part("FBBB"),
                                differentiate(s, Z, 17)[part("FBBB")], 17)[D];
            else if (s != D)
              G = differentiate(s, Z, 17)[D];
            col.row(k0++, 1).assign(mm(current, coordinates(G, f.h)));
          }
        assert(k0 == rows + st);

        auto all = contract_hook(u, H);
        // Independent contraction by the dimension ratio at the removed box.
        for (auto &[q, Z] : all)
          assert(q == t || Z.empty());
        if (inside(t, u)) {
          auto Y = all[t];
          int z = split(w, u, 1, 1).at(t).first;
          polyadd(Y, f.term.at(16),
                  -centre(centre(16 * ntab(w)) * inv(ntab(t))) * z);
          compact(Y);
          assert(Y.empty());
        }
        for (auto &t0 : parents) {
          auto q = part("FBBB");
          auto X = differentiate(
              part("HBBB"), differentiate(t0, all[t0], 17)[part("HBBB")], 17);
          auto Y = differentiate(q, X[q], 17);
          auto G = mm(current, coordinates(Y[D], f.h));
          col.row(k0++, 1).assign(G);
        }
        M = hcat(M, col);
      }
    }
  cout << "dimensions " << rows << " " << num << " " << M.n << endl;
  assert(num == 7 && M.n == 39);
  auto N = Factor(Mat(M.row(0, rows)));
  auto K = N.kernel();
  assert(!mm(M.row(0, rows), K).any());
  assert(Factor(Mat(M.row(16, 16))).r == 16);
  cout << "joint " << N.r << " " << Factor(Mat(M)).r << endl;
  assert(N.r == 31 && Factor(Mat(M)).r == 35);
  auto R = mm(M.row(rows, num), K);
  cout << "restriction " << M.n - K.n << " / " << rows << endl;
  assert(st == 5 && Factor(Mat(R.row(0, st))).r == 2 && Factor(Mat(R)).r == 4);
  for (int i = 0; i < R.m; i++) {
    cout << "row " << i << " rank " << Factor(Mat(R.row(0, i + 1))).r << endl;
  }
  cout << "pair " << serial(u) << " " << M.n << " " << rows << " "
       << Factor(Mat(R.row(0, st))).r << " " << Factor(Mat(R)).r << endl;
}
int main(int argc, char **argv) {
  assert(argc == 3);
  input(argv[1]);
  directory = argv[2];
  readins();
  readloop();
  flowcap = 16;
  // Length ten is only required for an unmarked circle.
  G[65] = {10, 0, 0, 'L'};
  D = part("DBBB");
  B = part("BBBBB");
  check(part("DDBB"));
  test(part("IBBBB"));
}
