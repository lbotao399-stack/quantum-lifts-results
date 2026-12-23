#pragma once
#include "paths.hpp"
using Head = tuple<Shape, int, int>; // next shape, next colour, edge
using TailKey = tuple<Shape, int, Shape>;
using Tools = map<Head, Frames>;
struct Range {
  int x, n;
};
struct Rest;
// Each of the width suffix coordinates sees the same run projector.
struct Part {
  int offset, width;
  Rest *core;
  Vec where;
};
struct Rest {
  int unpacked = 0;
  map<Key, Part> blocks;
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
  // A pure prefix of an equal-size run may still carry open colour.
  int spare = 0;
  bool factor_runs = true;
  map<Key, unique_ptr<Paths>> factors;
  Shape t;
  int goal;
  map<TailKey, Rest> parts;
  map<Shape, Layout> layouts;
  map<Shape, vector<Shape>> possible;
  Paths(Shape t, int b) : t(t), goal(b) {}
  const vector<Shape> &parents(const Shape &w);
  Rest &rest(const Shape &s, int a, const Shape &w);
  const Tools &edge(const Shape &s, int a, const Shape &w, int j, bool reverse);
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
  void prune(int y) {
    for (auto it = paths.parts.begin(); it != paths.parts.end();) {
      const Shape &w = get<2>(it->first);
      if (degree(paths.t) - degree(w) + len(w) < y)
        it = paths.parts.erase(it);
      else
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

using Panel = map<Head, Mat>;
Panel expand_edge(Paths &p, const Shape &s, int a, const Shape &w, int j,
                  View X);
Mat fold_edge(Paths &p, const Shape &s, int a, const Shape &w, int j,
              const Panel &input, int cols);
