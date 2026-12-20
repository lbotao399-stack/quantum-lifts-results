// Fixed-grid integer residual and orthogonality for every 143-level reference.
// A has 20 fractional bits on the random branch. On the structured branch
// it holds the exact orthogonal columns with 24 fractional bits and D has
// 40 fractional bits. Eigenvectors use 51, shifted eigenvalues 45.
#include <algorithm>
#include <cassert>
#include <cstdint>
using namespace std;
using I = int64_t;
using W = __int128_t;
static constexpr int n = 143;
static W absolute(W x) { return x < 0 ? -x : x; }
extern "C" void check_reference(const I *A, const I *D, const I *L, const I *V,
                                I *out) {
  W orth = 0, res = 0;
  for (int i = 0; i < n * n; i++) {
    assert(absolute(V[i]) <= W(1) << 51);
    assert(absolute(A[i]) <= (W(1) << (D ? 24 : 20)));
  }
  for (int i = 0; i < n; i++) {
    assert(absolute(L[i]) <= (W(1) << (D ? 45 : 53)));
    if (D)
      assert(0 <= D[i] && D[i] < (W(1) << 40));
  }
  for (int i = 0; i < n; ++i) {
    const I *u = V + i * n;
    for (int j = 0; j < n; ++j) {
      W f = 0, h = 0;
      const I *v = V + j * n, *a = A + j * n;
      for (int k = 0; k < n; ++k) {
        f += W(u[k]) * a[k];
        h += W(u[k]) * v[k];
      }
      if (i == j)
        h -= W(1) << 102;
      orth = max(orth, absolute(h));
      if (D) {
        // the ith approximate vector against the jth exact one
        assert(absolute(f) < (W(1) << 76));
        f *= 32 * D[j] - L[i];
      } else
        f = f * (W(1) << 25) - W(u[j]) * L[i];
      res = max(res, absolute(f));
    }
  }
  auto split = [](W a, I *o) {
    o[0] = I(a >> 60);
    o[1] = I(a & ((W(1) << 60) - 1));
    assert(o[0] >= 0 && (W(o[0]) << 60) + o[1] == a);
  };
  split(orth, out);
  split(res, out + 2);
}
