#include "scalar.hpp"
void test(const Part &t) {
  Plane g;
  g.read(t, 0);
  int d = degree(t);
  if (!g.h())
    return;
  Mat full(g.n(), 0);
  int n = 0;
  for (int m = 2; m <= t[0]; m += 2) {
    for (auto &q : remove_boxes(t, m)) {
      if (q.size() && q[0] < m)
        continue;
      auto &f = scalar(q, m);
      if (!f.h)
        continue;
      auto x = timesScalar(f, q, t, d - 12, d - 12);
      auto a = pack(g.w, x[d - 12], f.h);
      full = hcat(full, a);
      if (basisBytes > 380ull * 1024 * 1024)
        clear_frames();
    }
    n = Factor(mm(g.L, full)).r;
    if (n == g.h() && !getenv("FULL"))
      break;
  }
  auto r = mm(g.R, mm(g.L, full));
  assert(r.buf == full.buf);
  printf("scalar %s %d %d %d %d %.3f rss %ld\n", serial(t).c_str(), d, g.h(), n,
         full.n, now(), resident());
}
int main(int argc, char **argv) {
  input(argv[1]);
  readloop();
  directory = argv[2];
  setvbuf(stdout, nullptr, _IOLBF, 0);
  for (int i = 3; i < argc; i++)
    test(part(argv[i]));
}
