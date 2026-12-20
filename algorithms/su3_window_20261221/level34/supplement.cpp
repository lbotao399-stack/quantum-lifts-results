// Lower minor of the incoming map with specified closed columns appended.
// Every old column is rebuilt in the filtered 251 frames before use.
#include "../../frontier_20261220/generated.cpp"
// Renaming the unused old driver removes the implicit return of main.
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#define main signed_bound_main
#include "../flow.cpp"
#undef main
#pragma GCC diagnostic pop
#include <fstream>

static Shape diagram(istream &in) {
  Shape t;
  assert(in >> t);
  for (auto &v : t) {
    assert(v >= 'A' && v <= 'Z');
    v -= 'A' - 1;
  }
  return t;
}

static Matrices product(Paths &p, int y, const Shape &u, int b, int m, int k,
                        int low, int high) {
  assert(k >= 1 && k <= 3 && degree(p.t) == degree(u) + k);
  assert(y == m + (k == 1 ? 0 : k) && horizontal(u, p.t));
  assert(b == parent(p.goal, k == 3));
  Paths src(u, b);
  auto v = load(src, m, low, high), w = zeros(p.spaces(y), high - low);
  multiply(src, p, m, k, 0, v, w);
  return w;
}

static void restore(istream &in) {
  Shape t = diagram(in);
  int b, y, h, via, top, count, packets;
  assert(in >> b >> y >> h >> via >> top >> count >> packets);
  assert((via == 0 || via == 1) && !(via && (packets || top)));
  Paths p(t, b);
  Splits op(p);
  Data d;
  d.stable = h;
  d.generated = h + via;
  d.all = d.generated + int(packets != 0);
  assert(d.all && !records.count({t, b, y}));
  if (top) {
    assert(!count && !packets && y == degree(t));
    Mask mask;
    for (int m = 1; m <= y; ++m) {
      Filter stage(op, m, mask);
      mask = std::move(stage.pivots);
      if (m == y) {
        assert(int(stage.free.size()) == h);
        d.X = stage.right();
      }
      op.prune(m);
    }
  } else {
    d.X = zeros(p.spaces(y), 0);
    for (int j = 0; j < count; ++j) {
      Shape u = diagram(in);
      int i, m, k, n;
      assert(in >> i >> m >> k >> n);
      Vec cols(n);
      for (auto &v : cols)
        assert(in >> v);
      int source = int(via && j == count - 1);
      auto [stable, generated, all] = records.at({u, i, m});
      int size = source ? all : stable;
      if (source)
        assert(n == 1 && cols[0] == stable && k == 2 && all == stable + 1);
      assert(n && *min_element(cols.begin(), cols.end()) >= 0);
      assert(*max_element(cols.begin(), cols.end()) < size);
      auto v = product(p, y, u, i, m, k, 0, size);
      d.X = concat(d.X, v, cols);
    }
    if (packets) {
      auto v = zeros(p.spaces(y), 1);
      assert(int(v.size()) == packets);
      for (auto &[w, M] : v) {
        int n;
        assert(diagram(in) == w && (in >> n) && n == M.m);
        for (auto &x : M.buf) {
          int z;
          assert(in >> z);
          assert(centre(z) == z);
          x = z;
        }
      }
      d.X = concat(d.X, v, {0});
    }
  }
  closed(op, d.X, p.spaces(y + 1));
  d.save(p, y);
}

#include "augmented.hpp"

static void check(istream &in) {
  Shape t = diagram(in);
  int y, extra, count;
  assert(in >> y >> extra >> count);
  Paths p(t, 1);
  Splits op(p);
  op.bytes = size_t(160) << 20;
  int ncols = 0;
  vector<Matrices> columns;
  for (int j = 0; j < count; ++j) {
    Shape u = diagram(in);
    int b, m, k, low, n;
    assert(in >> b >> m >> k >> low >> n);
    auto [s, g, h] = records.at({u, b, m});
    if (j >= count - extra)
      assert((k == 2 || (k == 1 && g == h)) && low == s && n == 1 &&
             s + 1 == h);
    else
      assert(low == 0 && n == s);
    columns.push_back(product(p, y, u, b, m, k, low, low + n));
    ncols += n;
  }
  auto V = zeros(p.spaces(y), ncols);
  int at = 0;
  for (auto &v : columns) {
    int n = v.begin()->second.n;
    for (auto &[w, M] : v)
      V.at(w).col(at, n).assign(M);
    at += n;
  }
  assert(at == ncols && ncols > 0);
  columns.clear();
  closed(op, V, p.spaces(y + 1));
  Mask mask;
  for (int m = 0; m < y - 1; ++m) {
    Flow f(op, m, mask);
    mask = std::move(f.piv);
    op.prune(m + 1);
    op.doubles.clear();
  }
  int r = augmented(op, y - 1, mask, V);
  printf("%s %d %d %d %d\n", serial(t).c_str(), y, ncols - extra, extra, r);
  fprintf(stderr, "checked %s %.3f CPU %ld peak\n", serial(t).c_str(), now(),
          resident());
}

int main(int argc, char **argv) {
  assert(argc == 3);
  read_tables(argv[1]);
  assert(fold && unitary == 3 && P == 251);
  frame_cap = 96ull << 20;
  setvbuf(stdout, nullptr, _IOLBF, 0);
  ifstream in(argv[2]);
  int n;
  assert(in >> n);
  for (int j = 0; j < n; ++j) {
    restore(in);
    flush_slots();
  }
  fprintf(stderr, "restored %d signed parents\n", n);
  assert(in >> n);
  for (int j = 0; j < n; ++j) {
    check(in);
    flush_slots();
  }
  in >> ws;
  assert(in.eof());
}
