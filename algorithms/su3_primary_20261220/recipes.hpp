#pragma once
#include "form.hpp"
#include "ingest.hpp"

#include <sstream>

Shape decode(Shape s) {
  for (char &c : s)
    c -= 'A' - 1;
  return s;
}
using Word = vector<Shape>;
int bottom(int y) { return y % 2; }
