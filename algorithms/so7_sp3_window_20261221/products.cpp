#include "full_delete.hpp"
int main(int argc, char **argv) {
  assert(argc == 3);
  input(argv[1]);
  directory = argv[2];
  for (string name : {"DCCB", "EDD", "DDDA"}) {
    Part t = part(name);
    int p = degree(t) - 10;
    auto &g = readplane(t, p);
    auto T = deletion(t, p, 2);
    int r = Factor(Mat(T)).r;
    cout << P << " deletion " << name << " " << g.h() << " " << T.m << " " << r;
    if (name == "DCCB") {
      assert(g.h() == 2 && T.m == 3 && r == 2);
      for (int j = 0; j < T.m; j++)
        for (int k = 0; k < T.n; k++)
          cout << " " << int(T[j][k]);
    } else
      assert(!g.h());
    cout << endl;
  }
}
