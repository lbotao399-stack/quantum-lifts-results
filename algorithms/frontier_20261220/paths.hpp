#pragma once
#include "field.hpp"
#include <ctime>
#include <list>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <sys/resource.h>
#include <tuple>

using Shape = string; // entries are small nonnegative integers, one per byte
using Key = pair<Shape, int>;
using Pair = pair<int, int>;
inline int len(const Shape &s) { return int(s.size()); }
inline int degree(const Shape &s) { return accumulate(s.begin(), s.end(), 0); }
inline int width(const Shape &s, int i) { return i < len(s) ? s[i] : 0; }
inline int content(const Shape &s, int i) { return s[i] - 1 - i; }
inline bool inside(const Shape &s, const Shape &t) {
  if (len(s) > len(t))
    return false;
  for (int i = 0; i < len(s); i++)
    if (s[i] > t[i])
      return false;
  return true;
}
inline bool vertical(const Shape &s, const Shape &t) {
  if (!inside(s, t))
    return false;
  for (int i = 0; i < len(t); i++)
    if (t[i] > 1 + width(s, i))
      return false;
  return true;
}
inline bool horizontal(const Shape &s, const Shape &t) {
  if (!inside(s, t))
    return false;
  for (int i = 1; i < len(t); i++)
    if (t[i] > width(s, i - 1))
      return false;
  return true;
}
inline int sign(int x) { return x % 2 ? -1 : 1; }
inline int multiplicity(const Shape &w, int x) {
  return count(w.begin(), w.end(), x);
}
inline Shape remove_one(Shape s, int k) {
  s.erase(s.find(char(k)), 1);
  return s;
}
inline Shape add_one(Shape s, int k) {
  s.insert(lower_bound(s.begin(), s.end(), k), char(k));
  return s;
}
inline int passed(const Shape &s, int k) {
  int z = 0;
  for (int i : s) {
    if (i == k)
      return z;
    z += i - 1;
  }
  assert(false);
}
inline Shape drop(Shape s, int i) {
  assert(s[i] > width(s, i + 1));
  if (!--s[i])
    s.pop_back();
  return s;
}
inline Vec corners(const Shape &t) {
  Vec v;
  for (int i = 0; i < len(t); i++)
    if (t[i] > width(t, i + 1))
      v.push_back(i);
  return v;
}
inline int which(const Shape &s, const Shape &t) {
  for (int j : corners(t))
    if (drop(t, j) == s)
      return j;
  assert(false);
}
inline Shape serial(Shape v) {
  for (char &x : v)
    x += 'A' - 1;
  return v;
}
inline void show(FILE *f, const Shape &v) {
  fputc('[', f);
  for (int i = 0; i < len(v); i++)
    fprintf(f, "%s%d", i ? "," : "", int(v[i]));
  fputc(']', f);
}
inline double now() { return double(clock()) / CLOCKS_PER_SEC; }
inline long resident() {
  struct rusage r;
  getrusage(RUSAGE_SELF, &r);
  return r.ru_maxrss;
}
struct Vertex {
  int flip, dist;
  vector<Pair> step, incoming;
  vector<Mat> twist;
  int count(int b) const { return twist[b].n; }
};
struct Local {
  vector<tuple<int, int, int>> steps;
  Mat T, B;
  int find(int a, int i, int j) const {
    for (int k = 0; k < int(steps.size()); k++)
      if (steps[k] == make_tuple(a, i, j))
        return k;
    assert(false);
  }
};
struct Info {
  Vec mult;
  int terminal;
  vector<Pair> counts;
};
extern map<Shape, Info> info;
extern vector<Shape> diagrams;
extern int cap, fold, unitary;
extern vector<Vertex> nodes;
extern vector<vector<Local>> links;
void read_tables(const char *name);
inline int dim(const Shape &s, int a) { return info.at(s).mult[a]; }
inline int parent(int a, int parity) { return parity ? nodes[a].flip : a; }
int ntab(const Shape &t);
const vector<Shape> &grow(const Shape &s, const Shape &t, int n);
const map<Shape, Pair> &split(const Shape &s, const Shape &t, int i, int j);
int exchange(const Shape &s, const Shape &u, const Shape &t, const Shape &r,
             int i, int j);
int transport(const Shape &s, const Shape &u, const Shape &t, const Shape &r,
              int i, int j);
void flush_slots();

struct Branch {
  int a, h, x, n;
};
struct Index {
  int size = 0;
  vector<Branch> choices;
  int find(int a, int h) const {
    for (auto p : choices)
      if (p.a == a && p.h == h)
        return p.x;
    return -1;
  }
};
const Index &index1(const Shape &s, int b);
struct Frames {
  Mat E, D;
};
using Handle = shared_ptr<Frames>;
Handle one(const Shape &t, int b, int i);
void trim_frames(size_t budget);
extern size_t frame_cap;
Mat single2(const Shape &s, int a, const Shape &v, int c, int k);
inline View single(const Handle &B, const Shape &s, int a, int b, int h) {
  int x = index1(s, b).find(a, h);
  assert(x >= 0);
  return B->D.col(x, dim(s, a));
}
