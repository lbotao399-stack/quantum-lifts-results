#include "census.hpp"
int main(int argc, char **argv) {
  assert(argc == 2);
  read_tables(argv[1]);
  assert(unitary && !fold && P == 251);
  result = fopen("routes", "w");
  assert(result);
  for (auto &t : diagrams) {
    Paths p(t, 0);
    int d = degree(t);
    printf("%s", serial(t).c_str());
    for (int y = 1; y <= d; y++) {
      Dims s = p.spaces(y);
      int n = size_of(s);
      int h = 0;
      if (n) {
        Mat B(n, 0);
        fprintf(result, "{\"t\":");
        show(result, t);
        fprintf(result, ",\"Y\":%d,\"C\":%d,", y, n);
        Generated g(p, y, s, n, nullptr, nullptr, &B);
        h = g.data.all;
        g.data.save(p, y);
        fprintf(result, ",\"cartan\":%d}\n", h);
      }
      if (h)
        printf(" %d:%d/%d", y, h, n);
    }
    printf("\n");
    fflush(stdout);
    flush_slots();
  }
  assert(!fclose(result));
}
