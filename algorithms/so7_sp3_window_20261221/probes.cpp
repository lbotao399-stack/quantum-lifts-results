#include "scalar.hpp"
#include "transport.hpp"
int main(int argc, char **argv) {
  input(argv[1]);
  directory = argv[2];
  readins();
  readloop();
  length0 = 10;
  flowcap = 10;
  auto shape = part("BBBB");
  Shape quad(4, 6 * 2 + 5);
  assert(basis(quad, {shape, 0}).n == 1);
  for (string name : {"DBBBA", "CBBBAA", "CBBBB"}) {
    Part u = part(name);
    auto &b = readplane(u, 1);
    int rows = b.h();
    map<Key, int> layout;
    for (auto &[k, S] : parents_of(u, 1, 2)) {
      for (auto &s : S)
        if (filesystem::exists(fname(s, 0, "base"))) {
          auto &x = readplane(s, 0);
          for (int j = 0; j < hook(s, u, 1).n(); j++) {
            if (x.h())
              layout[{s, j}] = rows;
            rows += x.h();
          }
        }
    }
    assert(hook(shape, u, 1).n() == 1);
    Mat M(rows + 1, 0);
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
          if (r && width(w, r - 1) == width(w, r))
            continue;
          auto t = w;
          if (r == len(w))
            t += char(0);
          t[r]++;
          if (t[0] > 8)
            continue;
          const auto &f = scalar(t, 2);
          if (!f.h)
            continue;
          Mat col(rows + 1, f.h);
          if (f.term.size() > 2 && !f.term[2].empty()) {
            auto C = changeSlot(t, w, u, f.term[2]);
            testclass(u, 1, C);
            if (b.h())
              col.row(0, b.h()).assign(mm(b.L, pack(b.w, C.raw, f.h)));
            for (auto &[key, Y] : C.closed) {
              auto &[s, l] = key;
              auto &g = readplane(s, 0);
              if (g.h())
                col.row(layout.at(key), g.h())
                    .assign(mm(g.L, pack(g.w, Y, f.h)));
            }
          }
          if (f.term.size() > 10 && !f.term[10].empty()) {
            auto C = changeSlot(t, w, u, f.term[10]);
            auto &A = C.closed[{shape, 0}];
            if (A.count(quad))
              col.row(rows, 1).assign(A.at(quad));
          }
          M = hcat(M, col);
        }
      }
    int k = Factor(Mat(M.row(0, rows))).r, r = Factor(Mat(M)).r;
    cout << "probe " << name << " rows " << rows << " columns " << M.n
         << " rank " << k << " with product " << r << endl;
  }
  Part s = part("BBBB");
  for (string first : {"DBBBA", "CBBBAA"})
    for (string second : {"CCCBA", "DCBBA", "DCCB"}) {
      auto t = part(first), u = part(second);
      for (auto &w : remove_boxes(t, 1)) {
        if (!vertical(w, u))
          continue;
        Closed Z;
        Poly x{{quad, eye(1)}};
        onhook(Z, s, t, w, u, 0, x);
        auto &v = Z[{s, 0}];
        cout << "step " << first << " " << second << " " << serial(w) << " "
             << (v.count(quad) ? int(v.at(quad)[0][0]) : 0) << endl;
      }
    }
}
