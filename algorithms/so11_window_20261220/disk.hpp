#pragma once
#include "core.hpp"
#include <zlib.h>
#include <filesystem>
using namespace std;
Part part(string n) {
  for (auto &c : n) {
    assert(c >= 'A' && c <= 'Z');
    c -= 'A' - 1;
  }
  return n;
}
string directory;
string fname(const Part &t, int p, string suffix) {
  return directory + "/" + serial(t) + "-" + to_string(p) + "." + suffix;
}
struct File {
  gzFile f;
  explicit File(const string &s, bool wr = false) {
    f = gzopen(s.c_str(), wr ? "wb1" : "rb");
    if (!f) {
      cerr << "Failed to open " << s << endl;
      abort();
    }
    gzbuffer(f, 131072);
  }
  void close() {
    if (f) {
      assert(gzclose(f) == Z_OK);
      f = nullptr;
    }
  }
  ~File() { close(); }
  void put(const void *x, int n) {
    if (n)
      assert(gzwrite(f, x, n) == n);
  }
  void get(void *x, int n) {
    if (n)
      assert(gzread(f, x, n) == n);
  }
  void integer(int n) { put(&n, 4); }
  int integer() {
    int n;
    get(&n, 4);
    return n;
  }
  void write(const Shape &s) {
    integer(len(s));
    put(s.data(), len(s));
  }
  Shape shape() {
    Shape s(integer(), 0);
    get(s.data(), len(s));
    return s;
  }
  void write(const Vec &s) {
    integer(s.size());
    put(s.data(), 4 * s.size());
  }
  Vec numbers() {
    Vec s(integer());
    get(s.data(), 4 * s.size());
    return s;
  }
  void write(View m) {
    integer(m.m);
    integer(m.n);
    if (!m.n || !m.m)
      return;
    if (m.ld == m.n)
      put(m.a, m.n * m.m);
    else
      for (int i = 0; i < m.m; i++)
        put(m[i], m.n);
  }
  Mat matrix() {
    int m = integer(), n = integer();
    Mat M(m, n);
    get(M.buf.data(), M.size());
    return M;
  }
  void write(const Words &v) {
    integer(v.size());
    for (auto &[w, pos] : v) {
      write(w);
      integer(pos.n);
    }
  }
  Words words() {
    int m = integer(), x = 0;
    Words v;
    for (int j = 0; j < m; j++) {
      Shape w = shape();
      int n = integer();
      assert(n > 0);
      v.emplace(w, Pos{x, n});
      x += n;
    }
    assert(dim(v) == x && int(v.size()) == m);
    return v;
  }
};
Words flatten(const Grade &g) {
  Words r;
  for (auto &[s, v] : g)
    for (auto &[w, b] : v)
      assert(r.emplace(w, b).second);
  int n = 0;
  for (auto &[w, a] : r) {
    a.x = n;
    n += a.n;
  }
  return r;
}
struct Plane {
  Words w;
  Mat R, L;
  int h() const { return R.n; }
  int n() const { return R.m; }
  void save(const Part &t, int p) {
    File f(fname(t, p, "base"), true);
    f.integer(P);
    f.write(w);
    f.write(R);
    f.write(L);
  }
  void read(const Part &t, int p) {
    File f(fname(t, p, "base"));
    assert(f.integer() == P);
    w = f.words();
    R = f.matrix();
    L = f.matrix();
    assert(n() == dim(w) && L.m == R.n && L.n == R.m);
  }
};
void placeRows(View into, const Vec &row, View data) {
  assert(into.n == data.n && int(row.size()) == data.m);
  for (int i = 0; i < data.m; i++)
    copy_n(data[i], data.n, into[row[i]]);
}
void placeCols(View into, const Vec &col, View data) {
  assert(into.m == data.m && int(col.size()) == data.n);
  for (int i = 0; i < data.m; i++)
    for (int j = 0; j < data.n; j++)
      into[i][col[j]] = data[i][j];
}
struct Piece {
  Vec keep, raw;
  Mat A;
  void save(File &f) {
    f.write(keep);
    f.write(raw);
    f.write(A);
  }
  void read(File &f) {
    keep = f.numbers();
    raw = f.numbers();
    A = f.matrix();
  }
};
struct Section {
  vector<Piece> e, d;
  Mat U;
  int n = 0, m = 0;
  void save(const Part &t, int p) {
    File f(fname(t, p, "sol"), true);
    f.integer(P);
    f.integer(n);
    f.integer(m);
    f.write(U);
    for (auto a : {&e, &d}) {
      f.integer(a->size());
      for (auto &k : *a)
        k.save(f);
    }
  }
  void read(const Part &t, int p) {
    File f(fname(t, p, "sol"));
    assert(f.integer() == P);
    n = f.integer();
    m = f.integer();
    U = f.matrix();
    for (auto a : {&e, &d}) {
      a->resize(f.integer());
      for (auto &k : *a)
        k.read(f);
    }
  }
  Mat operator()(View X) const {
    assert(X.m == m);
    Mat A(U.n, X.n), out(n, X.n);
    if (!U.m || !X.n)
      return out;
    for (auto &q : d) {
      auto B = select_rows(X, q.raw);
      if (q.A.m)
        B = mm(q.A, B);
      placeRows(A, q.keep, B);
    }
    auto B = mm(U, A);
    for (auto &q : e) {
      auto C = select_rows(B, q.keep);
      if (q.A.n)
        C = mm(q.A, C);
      placeRows(out, q.raw, C);
    }
    return out;
  }
};
