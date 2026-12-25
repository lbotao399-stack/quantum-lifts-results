#include <cstddef>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <stdexcept>
#pragma once
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <memory>
#include <numeric>
#include <sys/mman.h>
#include <utility>
#include <vector>

#ifdef NDEBUG
#error This verifier needs assertions.
#endif
using namespace std;
using byte1 = int8_t;
using Int = ptrdiff_t;
using Vec = vector<int>;
extern int P;
extern double operations;
inline int mod(int x) { return P == 251 ? x % 251 : x % 239; }
inline byte1 centre(int x) {
  int a = mod(x);
  return a > P / 2 ? a - P : a < -(P / 2) ? a + P : a;
}
inline int inv(int a) {
  assert(mod(a));
  int x = 1;
  for (int e = P - 2; e; e /= 2) {
    if (e & 1)
      x = mod(x * a);
    a = mod(a * a);
  }
  return x;
}
inline Vec series(int n) {
  Vec v(n);
  iota(v.begin(), v.end(), 0);
  return v;
}
// Release large ephemeral matrices to the OS when the last owner dies.
// Keep ordinary allocation for the small sparse multiplicity spaces.
inline size_t active_bytes = 0;
template <class T> struct Arena {
  using value_type = T;
  Arena() = default;
  template <class U> Arena(const Arena<U> &) {}
  T *allocate(size_t n) {
    if (n * sizeof(T) < 262144)
      return std::allocator<T>().allocate(n);
    active_bytes += n * sizeof(T);
    if (active_bytes > (size_t(5300) << 20))
      throw std::bad_alloc();
    void *p = mmap(nullptr, n * sizeof(T), PROT_READ | PROT_WRITE,
                   MAP_PRIVATE | MAP_ANON, -1, 0);
    if (p == MAP_FAILED)
      throw std::bad_alloc();
    return static_cast<T *>(p);
  }
  void deallocate(T *p, size_t n) {
    if (n * sizeof(T) < 262144)
      std::allocator<T>().deallocate(p, n);
    else {
      active_bytes -= n * sizeof(T);
      assert(munmap(p, n * sizeof(T)) == 0);
    }
  }
  template <class U> bool operator==(const Arena<U> &) const { return true; }
  template <class U> bool operator!=(const Arena<U> &) const { return false; }
};
template <class T> using Buffer = std::vector<T, Arena<T>>;
struct View {
  byte1 *a;
  int m, n, ld;
  byte1 *operator[](int i) const { return a + Int(i) * ld; }
  View sub(int i, int j, int h, int w) const {
    assert(i >= 0 && j >= 0 && i + h <= m && j + w <= n);
    return {h && w ? (*this)[i] + j : a, h, w, ld};
  }
  View row(int i, int h) const { return sub(i, 0, h, n); }
  View col(int j, int w) const { return sub(0, j, m, w); }
  bool any() const;
  bool isId() const;
  void assign(View b) const;
  void plus(View b, int factor = 1) const;
  void setId() const;
};
struct Mat {
  int m = 0, n = 0;
  Buffer<byte1> buf;
  shared_ptr<byte1> backing;
  byte1 *start() const {
    return backing ? backing.get() : const_cast<byte1 *>(buf.data());
  }
  Mat() = default;
  Mat(int m, int n) : m(m), n(n), buf(Int(m) * n) {}
  explicit Mat(View b) : Mat(b.m, b.n) { view().assign(b); }
  byte1 *operator[](int i) const { return start() + Int(i) * n; }
  View view() const { return {(*this)[0], m, n, n}; }
  operator View() const { return view(); }
  View sub(int i, int j, int h, int w) const { return view().sub(i, j, h, w); }
  View row(int i, int h) const { return view().row(i, h); }
  View col(int j, int w) const { return view().col(j, w); }
  void clear() { *this = Mat(); }
  bool any() const { return view().any(); }
  size_t size() const { return Int(m) * n; }
};
inline Mat eye(int n) {
  Mat a(n, n);
  a.view().setId();
  return a;
}
Mat tr(View a);
Mat select_rows(View a, const Vec &x);
Mat select_cols(View a, const Vec &x);
void addmul(View c, View a, View b, int factor = 1);
inline Mat mm(View a, View b) {
  Mat c(a.m, b.n);
  addmul(c, a, b);
  return c;
}
Mat hcat(View a, View b);
inline Mat scale(Mat m, int f) {
  f = mod(f);
  for (auto &v : m.buf)
    v = centre(v * f);
  return m;
}

// Pivot rows in the order of the factorization and pivot columns in
// elimination order. The remaining rows can be used as annihilator seeds.
struct Factor {
  Mat A;
  Vec rows, cols, free;
  int r = 0;
  Factor() = default;
  explicit Factor(Mat &&a);
  Mat kernel() const;
  // Return X with X^t A[:,cols]=B^t and X[rows[r:]]=seed.
  Mat dual(View seed, View B) const;
  Mat inverse() const;
  Mat lower(bool transpose = false) const;
  Mat upper(bool transpose = false) const;

private:
  void panel(int i, int j, int h, int w, bool sample);
};
inline Mat invert(Mat a) { return Factor(std::move(a)).inverse(); }
