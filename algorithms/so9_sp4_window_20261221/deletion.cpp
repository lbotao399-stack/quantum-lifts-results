#include "full_delete.hpp"
int main(int argc, char **argv) {
  input(argv[1]);
  directory = argv[2];
  for (int j = 3; j < argc; j++) {
    Part t = part(argv[j]);
    int p = degree(t) - 12;
    auto &g = readplane(t, p);
    auto T = deletion(t, p, 2);
    int r = Factor(Mat(T)).r;
    cout << P << " deletion " << serial(t) << " " << g.h() << " " << T.m << " "
         << r << endl;
  }
}
