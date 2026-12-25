#include "rank.hpp"
#include <iostream>
using namespace std;
Mat harmonic() {
  Shape B{2}, C{3}, D{4};
  auto first = one(D, 0, 0);
  auto j = nodes[0].step.front().first;
  assert(nodes[0].step.size() == 1);
  auto second = one(C, j, 0);
  auto rec = mm(second->E, first->E);
  auto z = index1(B, j).find(0, 0);
  assert(z >= 0);
  auto q = rec.row(z, 1);
  auto h = Factor(Mat(q)).kernel();
  assert(h.m == 2 && h.n == 1 && !mm(q, h).any());
  cout << "trace " << int(q[0][0]) << " " << int(q[0][1]) << " harmonic "
       << int(h[0][0]) << " " << int(h[1][0]) << endl;
  return h;
}
using Recipe = tuple<Shape, int, int>;
map<Recipe, Matrices> hist;
map<int, Mat> gens;
Mat rep;
bool propagate = false;
int calls = 0, positive = 0;
void test(Shape t, int y, int nh) {
  string label = serial(t);
  Paths p(t, 0);
  auto space = p.spaces(y);
  auto n = size_of(space);
  if (!n)
    return;
  Mat all(n, 0);
  if (len(t) == 1 && y == degree(t) &&
      ((nh == 0 && y == 2) || (nh == 1 && y == 4)))
    all = gens.at(y);
  for (auto &[key, v] : hist) {
    auto &[s, k, e] = key;
    int h = degree(t) - degree(s);
    if ((h != 2 && h != 1 && h != 4) || e + (h == 4) != nh ||
        y != k + (h == 1 ? 0 : h) || !horizontal(s, t))
      continue;
    Paths q(s, 0);
    int b = v.begin()->second.n;
    Mat w(n, b);
    for (int i = 0; i < gens.at(h).m; i++) {
      auto z = zeros(space, b);
      multiply(q, p, k, h, i, v, z);
      w.view().plus(gather(z), gens.at(h)[i][0]);
    }
    all = hcat(all, w);
  }
  if (!all.n)
    return;
  auto pivot = Factor(Mat(all));
  if (!pivot.r)
    return;
  auto q = select_cols(all, pivot.cols);
  hist[{t, y, nh}] = scatter(q, space);
  if (propagate || (label == "DCC" && y == 8)) {
    Splits op(p);
    auto U = dense(op, p.spaces(y - 1), space);
    auto V = dense(op, space, p.spaces(y + 1));
    assert(!mm(V, q).any() && !mm(V, U).any());
    auto L = tr(Factor(tr(U)).kernel());
    auto v = mm(L, q);
    auto r = Factor(Mat(v));
    if (!propagate) {
      assert(y == 8 && nh <= 1 && r.r == 1 && Factor(Mat(U)).r == 103);
      if (!nh)
        rep = select_cols(q, Vec{r.cols.front()});
      calls++;
    } else {
      assert(r.r == int(y == 8 || label == "EDD" || label == "FDC"));
      positive += r.r;
    }
    cout << label << " " << (propagate ? y : nh) << " inputs " << all.n
         << " rank " << q.n << " incoming " << Factor(Mat(U)).r << " projected "
         << r.r;
    if (r.r)
      cout << " i " << r.rows[0] << " j " << r.cols[0] << " v "
           << int(v[r.rows[0]][r.cols[0]]);
    cout << endl;
  }
}
int main(int argc, char **argv) {
  read_tables(argv[1]);
  gens = {{1, eye(1)}, {2, eye(1)}, {4, harmonic()}};
  for (auto &t : diagrams) {
    if (!inside(t, {4, 3, 3}))
      continue;
    for (int y = 2; y <= min(8, degree(t)); y += 2)
      if (degree(t) - y <= 2)
        for (int n = 0; n <= y / 4; n++)
          test(t, y, n);
    flush_slots();
  }

  assert(calls == 2 && rep.n == 1);
  hist.clear();
  propagate = true;
  Shape base{4, 3, 3};
  Paths p(base, 0);
  hist[{base, 8, 0}] = scatter(rep, p.spaces(8));
  for (auto &t : diagrams) {
    if (!inside(base, t) || t == base)
      continue;
    if (!inside(t, {5, 4, 4}) && !inside(t, {6, 4, 3}) &&
        !inside(t, {4, 3, 3, 1, 1}) && !inside(t, {4, 4, 3, 1}) &&
        !inside(t, {5, 3, 3, 1}))
      continue;
    for (int y = 8; y <= min(10, degree(t)); y += 2)
      test(t, y, 0);
    flush_slots();
  }
  assert(positive == 11);
}
