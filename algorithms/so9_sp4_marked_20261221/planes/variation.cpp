#include "rank.hpp"
#include "slots.cpp"
#include <fstream>
using Line = map<Shape, int>;
using Step = vector<Shape>;
map<int, int> power;
map<Pair, vector<tuple<int, int, int>>> triples;
void setup() {
  ifstream f("../pow" + to_string(unitary));
  int i, j, a, b, c;
  while (f >> i && i >= 0) {
    f >> j;
    power[i] = centre(j);
  }
  while (f >> i && i >= 0) {
    f >> j >> a >> b >> c;
    triples[{i, j}].push_back({a, b, centre(c)});
  }
  assert(f);
}
Mat scalar(int h) {
  map<int, Mat> in;
  in[0] = eye(1);
  for (int j = 1; j <= h; j++) {
    Shape z(1, j);
    Shape l = j == 1 ? Shape() : Shape(1, j - 1);
    map<int, Mat> out;
    for (auto [b, k] : power) {
      if (!dim(z, b))
        continue;
      auto &v = out[b];
      v = Mat(dim(z, b), 1);
      auto B = one(z, b, 0);
      for (auto [a, w] : nodes[b].incoming)
        if (in.count(a))
          addmul(v, single(B, l, a, b, 0), in.at(a), k);
    }
    in = std::move(out);
  }
  return scale(std::move(in.at(0)), unitary);
}
Strip join(const Step &v, bool last) {
  Strip out{{{}, {1, 1}}};
  for (int i = 1; i < int(v.size()); i++) {
    Strip r;
    for (auto &[s, b] : out)
      for (auto &[w, d] : strip(v[i - 1], v[i], !last || i + 1 < v.size()))
        r[s + w] = {centre(b.first * d.first), centre(b.second * d.second)};
    out.swap(r);
  }
  return out;
}
Line swaprow(const Shape &s, const Line &v, int k) {
  Line w;
  for (auto &[p, x] : v)
    if (x) {
      int i = p[k], j = p[k + 1],
          d = width(s, j) - j - width(s, i) + i + (i == j);
      for (int r = 0; r < k; r++)
        d += (p[r] == j) - (p[r] == i);
      int q = inv(d);
      w[p] = centre(w[p] + x * q);
      if (abs(d) > 1) {
        Shape b = p;
        swap(b[k], b[k + 1]);
        w[b] = centre(w[b] + (1 - q) * x);
      }
    }
  return w;
}
Line reorder(const Shape &s, Line v, Vec order) {
  Vec z = series(order.size());
  for (int i = 0; i < (int)order.size(); i++) {
    int x = find(z.begin(), z.end(), order[i]) - z.begin();
    assert(x >= i && x < (int)order.size());
    while (x > i) {
      v = swaprow(s, v, x - 1);
      swap(z[x], z[x - 1]);
      x--;
    }
  }
  return v;
}
int coefficient(Step p, Step q, int kind) {
  static map<tuple<Step, Step, int>, int> memo;
  auto [it, fresh] = memo.try_emplace({p, q, kind});
  if (fresh) {
    Vec order = kind == 1   ? Vec{3, 4, 0, 5, 1, 2}
                : kind == 2 ? Vec{2, 3, 0, 1, 4}
                            : Vec{2, 0, 3, 1, 4};
    Line v;
    for (auto &[t, x] : join(p, true))
      v[t] = x.first;
    it->second = coeff(reorder(p.front(), v, order), join(q, false), false);
  }
  return it->second;
}
void vary(Paths &L, Paths &R, const Matrices &src, Matrices &dst) {
  Shape w(1, 2), pair(2, 2), triple(1, 3);
  auto &t = L.t;
  auto &v = R.t;
  for (auto &[entry, old] : L.layout(w).entry) {
    auto &[u, b] = entry;
    assert(old.h == 1);
    View X = src.at(w).row(old.x, old.n);
    if (!X.any())
      continue;
    auto add = [&](const Shape &s, int a, View E, int kind, int weight) {
      bool sp = kind == 1;
      int k = sp ? b : 0;
      Step p = sp ? Step{s, u, t, v} : Step{s, t, v};
      auto &tail = kind == 2 ? triple : pair;
      if (!dst.count(tail))
        return;
      for (auto &[key, pos] : R.layout(tail).entry) {
        auto &[r, c] = key;
        if (!inside(s, r) || degree(r) - degree(s) != (kind == 3 ? 1 : 2))
          continue;
        for (auto &[head, g] : R.pull(r, c, tail, tail.front())) {
          auto &[l, d, h] = head;
          assert(g.D.n == 1);
          if (sp && d != b)
            continue;
          for (auto &[m, n, z] : triples.at({a, k})) {
            if ((kind == 3 && (m != c || n != d)) || (kind != 3 && n != c))
              continue;
            for (auto &q : grow(s, r, 1)) {
              if (!dim(q, m))
                continue;
              Step out{s, q};
              if (kind != 3)
                out.push_back(r);
              if (kind != 2)
                out.push_back(l);
              out.push_back(v);
              int f = centre(centre(coefficient(p, out, kind) * weight) * z);
              if (!f)
                continue;
              Mat D(single(one(q, m, which(s, q)), s, a, m, 0));
              if (kind != 3)
                D = mm(single(one(r, c, which(q, r)), q, m, c, 0), D);
              if (E.n)
                D = mm(D, E);
              tensor_add(dst.at(tail).row(pos.x, pos.size()), X, f, D, g.D);
            }
          }
        }
      }
    };
    for (int i : corners(u)) {
      auto s = drop(u, i);
      int weight = centre(centre(ntab(s) * inv(ntab(u))) * degree(u));
      auto H = one(u, b, i);
      for (auto [a, h, r, n] : index1(s, b).choices)
        add(s, a, H->E.row(r, n), 1, weight);
    }
    add(u, b, {}, 2, 1);
    add(u, b, {}, 3, -2);
  }
}
