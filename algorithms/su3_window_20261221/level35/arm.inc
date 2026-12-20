#if defined(__aarch64__) && defined(__ARM_NEON)
#include <arm_neon.h>
static inline int8x8_t short_add(int8x8_t x, int8x8_t y, int8x8_t q, int p,
                                 int recip) {
  int16x8_t a = vmlal_s8(vmovl_s8(x), q, y);
  // A first high-half product leaves an integer in [-181,181].
  // On this interval the second rounded quotient is exact.
  a = vmlsq_n_s16(a, vqrdmulhq_n_s16(a, recip), p);
  a = vmlsq_n_s16(a, vqrdmulhq_n_s16(a, recip), p);
  return vmovn_s16(a);
}
#endif
void View::plus(View b, int q) const {
  assert(m == b.m && n == b.n);
  q = centre(q);
  if (!q || !m || !n)
    return;
  int h = m, w = n;
  if (ld == n && b.ld == n && Int(m) * n < 2147483647) {
    w = m * n;
    h = 1;
  }
  for (int i = 0; i < h; i++) {
    byte1 *x = (*this)[i];
    const byte1 *y = b[i];
    int j = 0;
#if defined(__aarch64__) && defined(__ARM_NEON)
    assert(P == 251 || P == 239);
    auto r = vdup_n_s8(q);
    int a = P == 251 ? 131 : 137;
    for (; j + 16 <= w; j += 16) {
      auto u = vld1q_s8(x + j), v = vld1q_s8(y + j);
      auto z = short_add(vget_low_s8(u), vget_low_s8(v), r, P, a);
      auto t = short_add(vget_high_s8(u), vget_high_s8(v), r, P, a);
      vst1q_s8(x + j, vcombine_s8(z, t));
    }
#endif
    for (; j < w; j++)
      x[j] = centre(x[j] + q * y[j]);
  }
}
