#include "field.hpp"
#include <cstdlib>
#include <ctime>
static uint64_t value = 32913;
static int random_number() {
  value = value * 6364136223846793005ULL + 1;
  return value >> 35;
}
static Mat draw(int m, int n) {
  Mat v(m, n);
  for (auto &x : v.buf)
    x = random_number() % P - P / 2;
  return v;
}
int main(int argc, char **argv) {
  int maxSize = argc > 1 ? atoi(argv[1]) : 1333;
  for (int prime : {251, 239}) {
    P = prime;
    for (int l = 0; l < 72; l++) {
      int h = random_number() % 83, k = random_number() % 83,
          w = random_number() % 83;
      if (l >= 60) {
        h = maxSize + random_number() % 100;
        w = maxSize / 2 + random_number() % (1 + maxSize / 2);
        k = (l % 3 == 1) ? w / 3 : w + 3;
      }
      Mat a = draw(h, k), b = draw(k, w);
      if (l % 4 == 0 && h > 0)
        for (int j = 0; j < h / 3; j++)
          fill_n(a[j], k, 0);
      if (l % 3 == 0)
        for (int j = 1; j < w; j += 3)
          for (int i = 0; i < k; i++)
            b[i][j] = b[i][j - 1];
      Mat c = mm(a, b);
      for (int z = 0; z < (l < 60 ? h * w : 3000) && h * w; z++) {
        int i = l < 60 ? z / w : random_number() % h,
            j = l < 60 ? z % w : random_number() % w;
        int64_t sum = 0;
        for (int u = 0; u < k; u++)
          sum += a[i][u] * b[u][j];
        assert(c[i][j] == centre(sum % P));
      }
      Factor F{Mat(c)};
      int r = F.r;
      assert(r <= k);
      auto g = F.kernel();
      assert(!mm(c, g).any());
      assert(select_rows(g, F.free).view().isId());
      Mat x = draw(h - r, 7), y = draw(r, 7);
      Mat out = F.dual(x, y);
      assert(mm(tr(select_cols(c, F.cols)), out).buf == y.buf);
      assert(select_rows(out, Vec(F.rows.begin() + r, F.rows.end())).buf ==
             x.buf);
      Mat d = select_rows(select_cols(c, F.cols),
                          Vec(F.rows.begin(), F.rows.begin() + r));
      if (r <= 320)
        assert(mm(d, invert(d)).view().isId());
      else
        assert(mm(F.lower(), F.upper()).buf == d.buf);
    }
    printf("%d field tests passed (%.3f Gflop)\n", prime, operations / 1e9);
  }
}
