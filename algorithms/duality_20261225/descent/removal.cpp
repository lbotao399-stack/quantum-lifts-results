// Use the same prefix frames for a state, its image and the two adjacent
// splits.
#include "profiles.hpp"

Mat twice(const Step &t, const Step &c) {
  Step r(t.begin() + 1, t.begin() + 3), s(c.begin() + 1, c.begin() + 3);
  return mm(pulled(t, c, 1), pulled(r, s, 1));
}

// Move the selected two singleton letters past the possible exterior pair.
// Removing the horizontal two-strip in the first row selects its unique path.
int flavour(const Step &p, const Shape &low) {
  int k = degree(p.back()) - degree(p.front()) - 2;
  assert(k == 0 || k == 2);
  if (!inside(p[0], low) || !vertical(p[0], low))
    return 0;
  Line v = expand(joined(p, true));
  if (k)
    v = reorder(p[0], v, {2, 3, 0, 1});
  int z = 0;
  for (auto &[q, f] : v)
    if (f && q.substr(k) == Shape(2, 0)) {
      assert(finish(p[0], q.substr(0, k)) == low);
      int m = k ? strip(p[0], low, true).at(q.substr(0, k)).second : 1;
      z = centre(z + f * m);
    }
  return z;
}

// In the matching basis retain the component in which the removed
// letters make a separate 2-cycle, with edges (1,2) and (3,0).
map<Shape, int> colour_pair(const Step &c) {
  map<Shape, int> out;
  int k = degree(c.back()) - degree(c.front()) - 4;
  assert(k == 0 || k == 2);
  Line v = reorder(c[0], expand(joined(c, sp)),
                   k ? Vec{4, 5, 1, 2, 3, 0} : Vec{1, 2, 3, 0});
  for (auto &[q, f] : v)
    if (f) {
      auto a = q.substr(0, k);
      Shape u = finish(c[0], a);
      if (!group(u) || !sub(c[0], u, sp))
        continue;
      int m = k ? strip(c[0], u, sp).at(a).second : 1;
      int h = keepEdges(u, c.back(), {{q.substr(k), 1}});
      out[u] = centre(out[u] + centre(f * m) * h);
    }
  return out;
}

Mat remove_pair(const Space &x, const Space &y) {
  Mat out(y.n, x.n);
  Shape packet = (x.y == degree(x.t)) ? Shape{} : Shape{2};
  int n = x.y - len(packet);
  int w = n * (n - 1) / 2;
  auto &terms = y.places.at(packet);
  for (auto &[key, a] : groupby(x, packet, 2))
    for (auto &[p, b] : a) {
      int z = flavour(p, y.t);
      if (!z)
        continue;
      Step u{p[0]};
      if (len(packet))
        u.push_back(y.t);
      for (auto &[c, f] : b) {
        auto D = twice(p, c);
        for (auto &[t, k] : colour_pair(c))
          if (k) {
            Step v{c[0]};
            if (len(packet))
              v.push_back(t);
            else
              assert(t == c[0]);
            assert(terms.count({u, v}));
            enter(out, centre(centre(z * k) * w), *f, terms.at({u, v}), D, {},
                  false);
          }
      }
    }
  return out;
}

int main(int argc, char **argv) {
  assert(argc == 5);
  P = atoi(argv[2]);
  readin(argv[1]);
  int r = atoi(argv[3]);
  Shape t = shape(argv[4]), s = t;
  s[0] -= 2;
  int d = degree(t);
  Space A(s, d - 4), B(s, d - 3), C(s, d - 2);
  erase_if(last[d - 2], [r](const Shape &q) { return q[0] < 2 * r + 2; });
  Space a(t, d - 2), b(t, d - 1), c(t, d);
  Mat lo = action(A, B, SPLIT), low = action(B, C, SPLIT);
  Mat hi = action(a, b, SPLIT), high = action(b, c, SPLIT);
  assert(!mm(low, lo).any() && !mm(high, hi).any());
  Mat D = remove_pair(b, B), E = remove_pair(c, C);
  Mat test = mm(low, D), ref = mm(E, high);
  if (test.buf != ref.buf) {
    int ratio = 0;
    for (size_t j = 0; j < test.size(); j++)
      if (ref.buf[j]) {
        ratio = centre(test.buf[j] * inv(ref.buf[j]));
        break;
      }
    cerr << "wrong scale " << ratio << endl;
    assert(ratio && scale(Mat(ref), ratio).buf == test.buf);
  }
  cout << "sizes " << a.n << " " << b.n << " " << c.n << " " << A.n << " "
       << B.n << " " << C.n << endl;
  dump("lo", lo);
  dump("low", low);
  dump("hi", hi);
  dump("high", high);
  dump("D", D);
  dump("E", E);
  if (sp) {
    auto m = symbols(b, 2 * r + 2);
    auto M = symbols(B, 2 * r);
    assert(!mm(m, hi).any() && !mm(M, lo).any());
    dump("upper-rows", m);
    dump("lower-rows", M);
    cout << "rows " << m.m << " " << M.m << endl;
  }
}
