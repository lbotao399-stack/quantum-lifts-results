// The scalar and one-hook restriction use the SO(11) endpoint resolution.
// In addition retain the full product of DDBB with the quadratic hook.
#include "deform.hpp"
#include "scalar.hpp"

void test(Part u) {
  const Part v = part("DDBB");
  const auto &profiles = scalar(v, 2).term.at(12);
  const auto weights = layout(profiles);
  assert(dim(weights) == 3 && profiles.size() == 3);
  assert(hook(v, u, 1).n() == 1);
  auto &open = readplane(u, 1);
  int rows = open.h();
  map<Key, int> offset;
  // A positive closed hook leaves at least twelve open slots.
  for (auto &[k, S] : parents_of(u, 1, 2))
    for (auto &s : S) {
      if (s != part("DDD"))
        continue; // the only possible nonempty identity at length twelve
      auto &g = readplane(s, 0);
      for (int l = 0; l < hook(s, u, 1).n(); l++) {
        offset[{s, l}] = rows;
        rows += g.h();
      }
    }
  Mat M(rows + 3, 0);
  // Apply the exterior-pair operation of ../so11_window_20261220/OPERATIONS.md.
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
        const auto &f = scalar(t, 2);
        if (!f.h)
          continue;
        Mat col(rows + 3, f.h);
        auto C = changeSlot(t, w, u, f.term.at(2));
        testclass(u, 1, C);
        if (open.h())
          col.row(0, open.h()).assign(mm(open.L, pack(open.w, C.raw, f.h)));
        for (auto &[key, Y] : C.closed) {
          if (Y.empty())
            continue;
          auto &g = readplane(key.first, 0);
          assert(key.first == part("DDD") && g.h() == 1);
          col.row(offset.at(key), g.h()).assign(mm(g.L, pack(g.w, Y, f.h)));
        }
        auto H = changeSlot(t, w, u, f.term.at(14));
        const auto &x = H.closed[{v, 0}];
        for (auto &[a, f0] : x)
          assert(weights.count(a));
        col.row(rows, 3).assign(pack(weights, x, f.h));
        M = hcat(M, col);
      }
    }
  auto K = Factor(Mat(M.row(0, rows))).kernel();
  auto Y = mm(M.row(rows, 3), K);
  assert(M.n - K.n == rows && Factor(Mat(Y)).r == 3);
  assert(!mm(M.row(0, rows), K).any());
  cout << serial(u) << " " << M.n << " " << rows << endl;
  for (int i = 0; i < M.m; i++) {
    for (int j = 0; j < M.n; j++)
      cout << int(M[i][j]) << " ";
    cout << endl;
  }
}

int main(int argc, char **argv) {
  assert(argc == 3);
  input(argv[1]);
  directory = argv[2];
  readins();
  readloop();
  flowcap = 14;
  test(part("EDDB"));
  test(part("DDDBA"));
}
