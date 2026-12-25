#pragma once
#include "paths.hpp"
using Head = tuple<Shape, int, int>; // next shape, next colour, edge
using TailKey = tuple<Shape, int, Shape>;
using Tools = map<Head, Frames>;
struct Range {
  int x, n;
};
struct Rest {
  int n = 0;
  map<Head, Range> ranges;
  Mat E, D;
  map<int, Tools> tools;
};
struct Position {
  int x, n, h;
  int size() const { return n * h; }
};
struct Layout {
  int size = 0;
  map<Key, Position> entry;
};
using Dims = map<Shape, int>;
struct Paths {
  Shape t;
  int goal;
  map<TailKey, Rest> parts;
  map<Shape, Layout> layouts;
  map<Shape, vector<Shape>> possible;
  Paths(Shape t, int b) : t(t), goal(b) {}
  const vector<Shape> &parents(const Shape &w);
  Rest &rest(const Shape &s, int a, const Shape &w);
  const Tools &pull(const Shape &s, int a, const Shape &w, int j);
  const Layout &layout(const Shape &w);
  Dims spaces(int y);
};
using Matrices = map<Shape, Mat>;
inline int size_of(const Dims &d) {
  int n = 0;
  for (auto &p : d)
    n += p.second;
  return n;
}
inline Matrices zeros(const Dims &d, int k) {
  Matrices a;
  for (auto &[w, n] : d)
    a[w] = Mat(n, k);
  return a;
}
using DoubleKey = tuple<Shape, int, Shape, int, int>;
struct Splits {
  Paths &paths;
  struct Packet {
    Position dst, src;
    Mat prefix, tail;
  };
  map<pair<Shape, Shape>, vector<Packet>> cache;
  size_t bytes = 0;
  void prune(int y) {
    for (auto it = paths.parts.begin(); it != paths.parts.end();) {
      const Shape &w = get<2>(it->first);
      if (degree(paths.t) - degree(w) + len(w) < y)
        it = paths.parts.erase(it);
      else
        ++it;
    }
    for (auto it = cache.begin(); it != cache.end();) {
      const auto &w = it->first.first;
      if (degree(paths.t) - degree(w) + len(w) < y) {
        for (auto &q : it->second)
          bytes -= q.prefix.size() + q.tail.size();
        it = cache.erase(it);
      } else
        ++it;
    }
  }
  map<DoubleKey, Mat> doubles;
  Splits(Paths &q) : paths(q) {}
  const Mat &first_pair(const Shape &s, int a, const Shape &v, int c, int k);
  // Insert the requested domain columns. A negative entry in outcol
  // means a column omitted using the preceding pivot rows.
  void insert(const Shape &w, const Shape &l, const Vec &outcol, View X);
  // Act on all columns, or with the transpose on all rows, independently
  // of any pivot decisions or packing of the elimination matrices.
  void apply(const Shape &w, const Shape &l, View X, View Y, bool transpose);
};
vector<Shape> targets(const Shape &w);
void tensor_add(View dst, View src, int f, View A, View B,
                bool transpose = false);
void multiply(Paths &input, Paths &output, int y, int kind, int k,
              const Matrices &src, Matrices &dst);
