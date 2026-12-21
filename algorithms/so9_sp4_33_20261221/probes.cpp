// At length fourteen test the products and total translations together.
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
  for (auto &[k, S] : parents_of(u, 1, 4))
    for (auto &s : S)
      if (filesystem::exists(fname(s, 0, "base"))) {
        auto &x = readplane(s, 0);
        for (int j = 0; j < hook(s, u, 1).n(); j++) {
          if (x.h())
            layout[{s, j}] = rows;
          rows += x.h();
        }
      }
  vector<Part> cases = {D, part("FBBB"), part("EBBBA"), part("DBBBB")};
  int num = 0;
  for (auto &s : cases)
    num += hook(s, u, 1).n();
  int st = num;
  vector<Part> parents;
  for (auto t : {part("HBBB"), part("GBBBA"), part("FBBBB")})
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
        auto &f = scalar(t, 2);
        if (!f.h)
          continue;
        Mat col(rows + num, f.h);
        auto C = changeSlot(t, w, u, f.term.at(4));
        testclass(u, 1, C);
        if (b.h())
          col.row(0, b.h()).assign(mm(b.L, pack(b.w, C.raw, f.h)));
        for (auto &[key, Y] : C.closed) {
          auto &[s, l] = key;
          auto &g = readplane(s, 0);
          if (g.h())
            col.row(layout.at(key), g.h()).assign(mm(g.L, pack(g.w, Y, f.h)));
        }
        auto H = changeSlot(t, w, u, f.term.at(14));
        int k0 = rows;
        for (auto &s : cases)
          for (int l = 0; l < hook(s, u, 1).n(); l++) {
            const auto &Z = H.closed[{s, l}];
            auto G = s == D ? Z : differentiate(s, Z, 17)[D];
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
          polyadd(Y, f.term.at(14),
                  -centre(centre(14 * ntab(w)) * inv(ntab(t))) * z);
          compact(Y);
          assert(Y.empty());
        }
        for (auto &t0 : parents) {
          auto q = part("FBBB");
          auto X = differentiate(t0, all[t0], 17);
          auto Y = differentiate(q, X[q], 17);
          auto G = mm(current, coordinates(Y[D], f.h));
          col.row(k0++, 1).assign(G);
        }
        M = hcat(M, col);
      }
    }
  auto K = Factor(Mat(M.row(0, rows))).kernel();
  auto R = mm(M.row(rows, num), K);
  assert(M.n - K.n == rows);
  cout << "pair " << serial(u) << " " << M.n << " " << rows << " "
       << Factor(Mat(R.row(0, st))).r << " " << Factor(Mat(R)).r << endl;
}
int main(int argc, char **argv) {
  assert(argc == 3);
  input(argv[1]);
  directory = argv[2];
  readins();
  readloop();
  flowcap = 14;
  D = part("DBBB");
  B = part("BBBBB");
  for (string n : {"DDBB", "DBBBB", "EBBBA", "FBBB"})
    check(part(n));
  check(part("HBBB"), "FBBB");
  check(part("GBBBA"), "FBBB");
  check(part("GBBBA"), "EBBBA");
  check(part("FBBBB"), "DBBBB");
  check(part("FBBBB"), "FBBB");
  test(part("GCCB"));
  test(part("GCBBA"));
  test(part("HBBBA"));
  test(part("FDBBA"));
  test(part("FCCBA"));
  test(part("HCBB"));
  test(part("IBBB"));
}
