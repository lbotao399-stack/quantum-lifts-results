// Transgress a closed excess-two factor. Same branches as Loop::get.
// Apply the last append to the dual rows in reverse to save space.
#include "transpose.hpp"
Mat transgress(Projected &eval, Part s, int k, Plane &a) {
  auto &t = eval.t;
  auto &b = eval.g;
  auto X = unpack(a.w, a.R);
  auto &c = hook(s, t, 2);
  Loop loop(s, k, 2, 0, X);
  Mat M(b.h(), 0);
  for (int h = 0; h < c.n(); h++) {
    Mat H(b.h(), a.h());
    for (int m = 0; m < int(c.u.size()); m++) {
      auto &u = c.u[m];
      for (int r = 1; r <= k; r++)
        for (auto &[v, w, f] : branch(s, u, t, r - 1, 1))
          for (int i = 0; i < 2; i++)
            for (int j = 0; j < 2; j++)
              for (auto &[letter, scale] : terminal[r][j][1 - i]) {
                int p = J(letter);
                int z = centre(centre(2 * r * f) * scale);
                z = centre(centre(z * spinfactor[p][p][0]) * c.E[m][h]);
                if (!z)
                  continue;
                State prev{v, p};
                auto &Y = loop.fill(w, prev, 2, i, 1 - j, 1);
                for (auto &[word, L] : Y) {
                  auto tail = add_one(word, letter);
                  auto it = b.w.find(tail);
                  if (it == b.w.end())
                    continue;
                  auto [at, fresh] = eval.last.try_emplace({tail, letter});
                  if (fresh)
                    at->second = peel(tail, {t, 0}, letter,
                                      b.L.col(it->second.x, it->second.n));
                  if (at->second.count(prev))
                    addmul(H, at->second.at(prev), L,
                           z * sign(odd(letter) * after(word, letter)));
                }
              }
    }
    M = hcat(M, H);
  }
  return M;
}
void test(Part t) {
  auto &b = readplane(t, 3);
  Mat M(b.h(), 0);
  Projected eval(t, b);
  for (auto &[k, S] : parents_of(t, 1, 4))
    for (auto &s : S) {
      auto &a = readplane(s, 1);
      if (!a.h())
        continue;
      auto X = unpack(a.w, a.R);
      for (int h = 0; h < hook(s, t, 1).n(); h++) {
        Mat F(b.h(), a.h());
        eval.loop(F.view(), s, h, X, 1);
        M = hcat(M, F);
      }
    }
  int before = Factor(Mat(M)).r;
  auto s = part("ECC");
  auto &a = readplane(s, 0);
  assert(a.h() == 1);
  Mat v = transgress(eval, s, 4, a);
  assert(v.n == 1);
  // Also append every path in the forward order. Check the unreduced
  // differential before using the projected column in the joint minor.
  auto src = unpack(a.w, a.R);
  auto all = Loop(s, 4, 2, 0, src).get(t);
  assert(all.size() == 1 && all[0].size() == 22);
  assert(mm(b.L, pack(b.w, all[0], 1)).buf == v.buf);
  assert(actop(t, all[0], 2).empty());
  zeroOperator(actop(t, all[0], 0), t);
  M = hcat(M, v);
  Factor f{Mat(M)};
  cout << "higher " << serial(t) << " " << before << " " << f.r << " rows";
  f.rows.resize(f.r);
  for (int i : f.rows)
    cout << " " << i;
  cout << " columns";
  for (int j : f.cols)
    cout << " " << j;
  auto A = select_rows(select_cols(M, f.cols), f.rows);
  assert(mm(A, invert(Mat(A))).view().isId());
  cout << " values";
  for (int x : A.buf)
    cout << " " << x;
  cout << endl;
}
int main(int argc, char **argv) {
  input(argv[1]);
  directory = argv[2];
  readloop();
  for (int i = 3; i < argc; i++) {
    test(part(argv[i]));
    planes.clear();
  }
}
