// clang-format off
#include "direct.hpp"
#include "solve.cpp"
#include "split.cpp"
#include "closepanel.hpp"
// clang-format on
void solve_open(View U, View D) { solve(U, D, false, false); }
static int nonzero(const Matrices &A) {
  int count = 0;
  for (auto &[w, X] : A)
    for (int i = 0; i < X.m; ++i)
      for (int j = 0; j < X.n; ++j)
        count += bool(X[i][j]);
  return count;
}
static Matrices readcol(Paths &p, int y, const string &file, int cols = 0,
                        int take = 0, bool augmented = false) {
  auto s = p.spaces(y);
  auto X = zeros(s, 1);
  ifstream f(file, ios::binary);
  assert(f);
  int z = 1;
  if (!cols) {
    assert(f.read((char *)&cols, 4) && cols >= 1);
    if (augmented) {
      Mat R(1, cols);
      assert(f.read((char *)R[0], cols));
      for (take = 0; take < cols && !R[0][take]; ++take) {
      }
      assert(take < cols);
      z = inv(R[0][take]);
    }
  }
  assert(take >= 0 && take < cols);
  for (auto &[w, A] : X) {
    Mat B(A.m, cols);
    assert(f.read((char *)B[0], B.size()));
    A.view().plus(B.col(take, 1), z);
    printf("read %s %s %d %d %d of %d nonzero %d\n", file.c_str(),
           serial(w).c_str(), A.m, A.n, take, cols, A.any());
  }
  assert(f.peek() == EOF);
  return X;
}
static void writecol(const Matrices &x, const string &name) {
  ofstream f(name, ios::binary);
  assert(f);
  int m = 0;
  for (auto &[w, A] : x) {
    m += A.m;
    assert(A.n == 1 && f.write((char *)A[0], A.size()));
  }
  f.close();
  assert(f);
  printf("saved %s %d nonzero %d at %.3f live%zu\n", name.c_str(), m,
         nonzero(x), now(), active_bytes >> 20);
}
static Matrices delta(Paths &p, const Matrices &x, int y) {
  auto hi = p.spaces(y + 1);
  auto r = zeros(hi, 1);
  Splits q(p);
  for (auto &[w, z] : x)
    if (z.any())
      for (auto &l : targets(w))
        if (hi.count(l)) {
          if (w == add_one(l, 2))
            pair_panel(q, w, l, z, r.at(l));
          else
            q.apply(w, l, z, r.at(l), false);
        }
  printf("split %s at %d rows %d nonzero %d t%.3f mem%zu\n",
         serial(p.t).c_str(), y, size_of(hi), nonzero(r), now(),
         active_bytes >> 20);
  return r;
}
static void add(Matrices &A, const Matrices &B) {
  assert(A.size() == B.size());
  for (auto &[w, Z] : A)
    Z.view().plus(B.at(w));
}
static void release(Paths &p) {
  for (auto &[_, a] : p.parts)
    a.tools.clear();
}
int main(int argc, char **argv) {
  setvbuf(stdout, nullptr, _IOLBF, 0);
  read_tables("table");
  frame_cap = 135ull << 20;
  assert(argc == 5);
  string mode = argv[1], name = argv[2];
  int y = atoi(argv[3]), b = atoi(argv[4]);
  Shape s = name;
  for (auto &i : s)
    i -= 64;
  Shape t = erase_three(s), r = erase_three(t);
  Paths S(s, b), V(t + char(2), b), W(r + char(2) + char(2), b);
  ifstream cas("casimir");
  if (mode == "seed" || mode == "direct") {
    auto x = readcol(S, y, name + ".seed");
    assert(!nonzero(delta(S, x, y)));
    release(S);
    if (mode == "seed") {
      auto z = Fan(S, V, cas).run(x, y);
      writecol(z, "first.bin");
      release(S);
      release(V);
      assert(!nonzero(delta(V, z, y)));
    } else {
      auto w = Direct(S, W, cas).run(x, y);
      writecol(w, "direct.bin");
      release(S);
      release(W);
      auto B = delta(W, w, y - 1);
      writecol(B, "out.bin");
    }
  } else if (mode == "square") {
    auto v = readcol(V, y, "first.bin", 1);
    auto F = FullTriangle(V, W, cas, r + char(2)).run(v, y);
    writecol(F, "square.bin");
    add(F, readcol(W, y, "out.bin", 1));
    assert(!nonzero(F));
    printf("second equation checked on %d rows\n", size_of(W.spaces(y)));
  } else {
    assert(mode == "correct");
    auto X = readcol(V, y - 1, "solution.bin", 0, 0, true);
    auto D = delta(V, X, y - 1);
    add(D, readcol(V, y, "first.bin", 1));
    assert(!nonzero(D));
    release(V);
    auto F = FullTriangle(V, W, cas, r + char(2)).run(X, y - 1);
    writecol(F, "iterated.bin");
    add(F, readcol(W, y - 1, "direct.bin", 1));
    writecol(F, "residual.bin");
    release(V);
    release(W);
    assert(!nonzero(delta(W, F, y - 1)));
  }
}
