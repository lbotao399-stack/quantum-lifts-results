// Fill the degree-eleven open rows with no quadratic positive hook.
#include "deform.hpp"
#include "scalar.hpp"
int main(int argc, char **argv) {
  assert(argc == 3);
  input(argv[1]);
  directory = argv[2];
  readins();
  readloop();
  for (auto S : {"FE", "FDA", "FCB", "EDB", "DDC"}) {
    auto t = part(S);
    auto &p = readplane(t, 1);
    assert(p.h() == 1 && degree(t) == 11);
    int hit = 0;
    for (auto &[k, A] : parents_of(t, 1, 6)) {
      if (k < 4)
        continue;
      for (auto &s : A) {
        auto &a = scalar(s, 2);
        if (!a.h)
          continue;
        auto W = Loop(s, k, 1, k, a.term[0]).get(t);
        for (auto &z : W) {
          assert(actop(t, z, 2).empty());
          zeroOperator(actop(t, z, 0), t);
          auto M = mm(p.L, pack(p.w, z, a.h));
          if (M.any() && !hit) {
            hit = k;
            cout << "nonquadratic " << S << " " << k << " " << serial(s) << " "
                 << Factor(Mat(M)).r << endl;
          }
        }
      }
    }
    assert(hit == 4);
  }
}
