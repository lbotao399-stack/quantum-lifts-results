#pragma once
#include "rank.hpp"
extern FILE *result;
struct Data {
  int stable = 0, generated = 0, all = 0;
  Matrices X;
  void save(const Paths &p, int y) const;
};
struct Generated {
  Data data;
  // In the filtered calculation L is a complete annihilating dual.
  // For the independent calculation B is the entire incoming image.
  Generated(Paths &paths, int y, const Dims &space, int h, const Matrices *L,
            const Matrices *R, const Mat *B);
};
void dump(const Matrices &X);
void primary(Paths &p);
void alternate(Paths &p);
