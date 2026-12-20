#pragma once
#include "tail.hpp"
using Mask = map<Shape, Vec>;
using Coord = pair<Shape, int>;
using Labels = vector<Coord>;
struct Stage {
  Shape w;
  Factor factor;
  Matrices below;
  Mat K;
  Labels labels;
  int previous;
};
struct Filter {
  Dims domain, image;
  Labels free;
  Mask pivots;
  vector<Stage> record;
  int rank = 0;
  Filter() = default;
  Filter(Splits &op, int y, const Mask &old);
  Matrices right() const;
  Matrices left(const Labels &labels) const;
  void thin();
};
Mat dense(Splits &op, const Dims &domain, const Dims &image);
Mat gather(const Matrices &v);
Matrices scatter(View a, const Dims &d);
Mat evaluate(const Matrices &L, const Matrices &R);
void closed(Splits &op, const Matrices &x, const Dims &target,
            bool transpose = false);
extern bool verbose;
