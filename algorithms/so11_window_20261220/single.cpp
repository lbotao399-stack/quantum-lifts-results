#include "insert.hpp"
map<Key, Plane> table;
Plane &plane(const Part &t, int p) {
  auto [it, add] = table.try_emplace({t, p});
  if (add)
    it->second.read(t, p);
  return it->second;
}
void test(const Part &t, int p) {
  auto &g = plane(t, p);
  if (!g.h())
    return;
  Mat A(g.h(), 0);
  int d = degree(t);
  int parts[5]{};
  for (int q = 1; q <= p - 1; q++) {
    int j = p - q - 1;
    set<Part> sources;
    for (int k = 2; d - k - q >= 12 + j; k += 2) {
      Part v = t;
      auto rec = [&](auto &&self, int i, int m) -> void {
        if (!m) {
          auto l = v;
          while (l.size() && !l.back())
            l.pop_back();
          for (auto &s : remove_boxes(l, k))
            sources.insert(s);
          return;
        }
        if (i < m - 1)
          return;
        self(self, i - 1, m);
        if (v[i] > width(v, i + 1)) {
          --v[i];
          self(self, i - 1, m - 1);
          ++v[i];
        }
      };
      rec(rec, len(t) - 1, q);
    }
    Mat B(g.h(), 0);
    for (auto &s : sources) {
      if (!filesystem::exists(fname(s, j, "base")))
        continue;
      int k = d - degree(s) - q;
      auto &a = plane(s, j);
      if (!a.h() || !hook(s, t, q).n())
        continue;
      auto x = unpack(a.w, a.R);
      Loop op(s, k, q, 0, x);
      auto v = op.get(t);
      for (auto &r : v)
        B = hcat(B, mm(g.L, pack(g.w, r, a.h())));
      if (basisBytes > (650ull << 20))
        clear_frames();
    }
    parts[q] = B.n;
    A = hcat(A, B);
    if (B.n)
      printf(" part %s %d q%d %d %d %d\n", serial(t).c_str(), p, q, B.n, g.h(),
             Factor(Mat(B)).r);
  }
  if (!A.n)
    return;
  int r = Factor(Mat(A)).r;
  printf("delta %s %d %d %d %d", serial(t).c_str(), p, g.h(), A.n, r);
  for (int m : parts)
    printf(" %d", m);
  printf(" %.3f %ld\n", now(), resident());
}
int main(int argc, char **argv) {
  assert(argc >= 3);
  input(argv[1]);
  readloop();
  directory = argv[2];
  setvbuf(stdout, nullptr, _IOLBF, 0);
  for (int j = 3; j < argc; j++) {
    auto t = part(argv[j]);
    for (int p = 2; p <= degree(t) - 12; p++)
      test(t, p);
    clear_frames();
    table.clear();
  }
}
