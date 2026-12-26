#include "profiles.hpp"

#include "append.hpp"

#include "planes.hpp"

Mat sample(const Space &u, const Space &v, int r, int k) {
  auto q = action(u, v, SPLIT);
  Factor L(tr(q));
  assert(L.r == r);
  std::mt19937 gen(119);
  Mat seed(q.n - r, k);
  for (auto &z : seed.buf)
    z = centre(gen() % P);
  Mat T = L.dual(seed, Mat(r, k));
  assert(!mm(q, T).any());
  return T;
}

int main(int argc, char **argv) {
  assert(argc == 3);
  P = atoi(argv[2]);
  readin(argv[1]);
  assert(!sp);
  for (auto &[y, parts] : last)
    for (auto &q : parts)
      if (q[0] >= 10)
        admissible[y].push_back(q);
  auto t = shape("EDBBB");
  Space e = ideal(t, 14), f = ideal(t, 15);
  Space E(t, 14);
  auto M = allsymbols(E);
  auto relations = mm(M, insub(e, E, sample(e, f, 1230, 36)));
  cout << "identity symbols " << M.m << " " << rankOf(relations) << endl;
  assert(rankOf(relations) == 13);
  Mat all = relations;
  for (string label : {"EBBBB", "DCBBB"}) {
    auto s = shape(label);
    Space x(s, 12), z(s, 13);
    auto y = sample(x, z, label == "EBBBB" ? 181 : 385, 10);
    auto symbols = mm(allsymbols(x), y);
    auto J = Factor(Mat(symbols)).cols;
    assert(J.size() == 4);
    auto v = mm(M, cup(x, E, select_cols(y, J)));
    int gain = rankOf(hcat(relations, v)) - 13;
    cout << "products " << P << " " << label << " " << rankOf(v) << " " << gain
         << endl;
    all = hcat(all, v);
  }
  dump("profiles", all);
  cout << "joint " << rankOf(all) << endl;
}
