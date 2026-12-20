#include "delete.hpp"
int main(int argc, char **argv) {
  input(argv[1]);
  directory = argv[2];
  setvbuf(stdout, nullptr, _IOLBF, 0);
  for (int i = 3; i < argc; i++) {
    auto t = part(argv[i]);
    for (int p = 0; p <= degree(t) - 14; p++) {
      auto &g = readplane(t, p);
      if (!g.h())
        continue;
      auto a = scalar_primitive(t, p);
      printf("primitive %s %d %d %d %.3f %ld\n", serial(t).c_str(), p, g.h(),
             a.n, now(), resident());
    }
    if (basisBytes > 160e6)
      clear_frames();
    planes.clear();
  }
}
