#include "matrices.cpp"
// Rows on the kernel of finite evaluation in the matching basis.
// Retain a specified edge and the coefficient of its predecessor at each step.
void dump(const string &name, const Mat &v) {
  ofstream f(name, ios::binary);
  assert(f);
  if (v.size())
    f.write(reinterpret_cast<const char *>(v.buf.data()), v.size());
  f.close();
  assert(f);
}

int keepEdges(const Shape &a, const Shape &c, const Line &state) {
  int h = 0;
  for (auto &[path, k] : state)
    if (k) {
      Shape s = a;
      int z = k;
      for (int j = 0; j < len(path); j += 2) {
        Shape t = finish(s, path.substr(j, 2));
        if (!group(t)) {
          z = 0;
          break;
        }
        assert(edge(s, t) == path.substr(j, 2));
        z = centre(z * canonical(t).dual.at(s));
        s = t;
      }
      if (z)
        assert(s == c);
      h = centre(h + z);
    }
  return h;
}
int correlation(const Step &p, const Vec &pattern) {
  static map<pair<Step, Vec>, int> seen;
  auto [it, first] = seen.try_emplace({p, pattern});
  if (first) {
    assert(int(pattern.size()) == 2 * (int(p.size()) - 1));
    Line w = expand(joined(p, sp));
    w = reorder(p.front(), w, pattern);
    it->second = keepEdges(p.front(), p.back(), w);
  }
  return it->second;
}
// One prescribed tableau on single letters, last singleton removed.
template <class F> void peel(const Shape &t, int c, int i, F body) {
  Shape s = drop(t, i);
  if (!dim(t, c))
    return;
  auto frame = one(t, c, i);
  for (auto [a, h, x, n] : index1(s, c).choices)
    body(s, a, frame->E.row(x, n));
}
bool allEven(const Shape &t) {
  for (auto x : t)
    if (x % 2)
      return false;
  return true;
}
// The all-quadratic scalar prefix. One tableau suffices for this lower bound.
const Mat &pairsOnly(const Shape &t, int c) {
  static map<Key, Mat> m;
  auto [it, first] = m.try_emplace({t, c});
  Mat &out = it->second;
  if (!first)
    return out;
  out = Mat(1, dim(t, c));
  if (!group(verts[c]) || !allEven(t))
    return out;
  if (t.empty()) {
    assert(!c);
    out[0][0] = 1;
    return out;
  }
  int i = len(t) - 1;
  peel(t, c, i, [&](const Shape &s, int b, View E) {
    peel(s, b, i, [&](const Shape &u, int a, View D) {
      if (!group(verts[a]))
        return;
      int w = correlation({verts[a], verts[b], verts[c]}, {1, 2, 3, 0});
      if (!w)
        return;
      auto &z = pairsOnly(u, a);
      if (z.any())
        addmul(out, mm(z, D), E, w);
    });
  });
  return out;
}
void fillrow(Mat &M, const Form &f, const Mat &v, int w) {
  for (auto &[offset, m] : f.mix)
    M.col(offset, f.n).plus(v, centre(w * m));
}
Mat rowStack(vector<Mat> &x, int n) {
  int k = 0;
  for (auto &v : x)
    k += v.m;
  Mat z(k, n);
  k = 0;
  for (auto &v : x) {
    z.row(k, v.m).assign(v);
    k += v.m;
  }
  return z;
}
using EndMap = map<Step, const Form *>;
// Project the final group of ordinary letters onto its symmetric slot type.
// E is in the dual frame, so use the second strip coordinate.
template <class F>
void sequences(const Shape &t, int c, const Shape &s, Step extra, F body) {
  if (!horizontal(s, t))
    return;
  for (auto &[path, coef] : strip(s, t, false)) {
    auto down = [&](auto &&self, const Shape &q, int i, int j, Step &p,
                    const Mat &mid) -> void {
      if (!j) {
        if (!group(verts[i]))
          return;
        Step v(p.rbegin(), p.rend());
        v.insert(v.end(), extra.begin(), extra.end());
        body(v, i, mid, coef.second);
        return;
      }
      peel(q, i, path[j - 1], [&](const Shape &u, int a, View D) {
        if (j == 1 && !group(verts[a]))
          return;
        p.push_back(verts[a]);
        Mat w = mid.m ? mm(D, mid) : Mat(D);
        if (w.any())
          self(self, u, a, j - 1, p, w);
        p.pop_back();
      });
    };
    Step p{verts[c]};
    down(down, t, c, len(path), p, Mat());
  }
}
Vec cyclic(int k) {
  auto w = series(2 * k);
  rotate(w.begin(), w.begin() + 1, w.end());
  return w;
}
const Mat &first4(const Shape &t, int c, const Shape &s) {
  static map<tuple<Shape, int, Shape>, Mat> memo;
  auto [it, first] = memo.try_emplace({t, c, s});
  auto &v = it->second;
  if (!first)
    return v;
  v = Mat(1, dim(t, c));
  if (group(verts[c]) && allEven(s))
    sequences(t, c, s, {}, [&](const Step &p, int a, const Mat &M, int z) {
      int k = correlation(p, {1, 2, 3, 4, 5, 6, 7, 0});
      if (k)
        addmul(v, pairsOnly(s, a), M, centre(z * k));
    });
  return v;
}
const Mat &headRow(const Shape &t, int c, const Shape &s) {
  return t == s ? pairsOnly(t, c) : first4(t, c, s);
}
const Mat &endRow(const Shape &t, int c, const Shape &s, const Shape &u,
                  const Step &e) {
  static map<tuple<Shape, int, Shape, Shape, Step>, Mat> cache;
  auto [it, first] = cache.try_emplace({t, c, s, u, e});
  auto &v = it->second;
  if (!first)
    return v;
  v = Mat(1, dim(t, c));
  int k = degree(t) - degree(u) + int(e.size());
  assert(k == 2 || k == 4);
  sequences(t, c, u, e, [&](const Step &p, int a, const Mat &M, int z) {
    int w = correlation(p, cyclic(k));
    // Two exterior packets also admit a separated cyclic order.
    if (e.size() == 2 && k == 4)
      w = centre(2 * w + correlation(p, {1, 4, 5, 2, 3, 6, 7, 0}));
    if (w) {
      auto &q = headRow(u, a, s);
      if (M.m)
        addmul(v, q, M, centre(z * w));
      else
        v.view().plus(q, centre(z * w));
    }
  });
  return v;
}
const map<Shape, int> &lastSwap(const Shape &a, const Step &p) {
  static map<pair<Shape, Step>, map<Shape, int>> cache;
  auto [it, first] = cache.try_emplace({a, p});
  auto &v = it->second;
  if (!first)
    return v;
  // The second single and the first special letter change order.
  auto w = move_blocks(a, lift(a, p[0], p[1], sp, sp), 2, 2);
  grow2(a, p[1], sp, [&](Shape b) {
    if (!sub(b, p[1], sp) || !group(b))
      return;
    int z = coeff(w, lift(a, b, p[1], sp, sp), true);
    if (z) {
      int x = correlation({b, p[1], p[2]}, cyclic(2));
      if (x)
        v[b] = centre(z * x);
    }
  });
  return v;
}
void quartics(vector<Mat> &rows, const Shape &t, const EndMap &sections, int n,
              int N) {
  // n non-singletons. Pure quartic, or a quartic with one or two such letters.
  auto emit = [&](const Shape &h, const Shape &u, const Shape &s, bool two) {
    Mat M(1, N);
    for (auto &[p, f] : sections) {
      int c = id.at(p[0]);
      if (!n) {
        fillrow(M, *f, first4(t, c, s), 1);
      } else if (!two) {
        Step e(p.begin() + 1, p.end());
        fillrow(M, *f, endRow(t, c, s, u, e), 1);
      } else {
        int j = which(h, t);
        peel(t, c, j, [&](const Shape &v, int a, View E) {
          for (auto &[b, z] : lastSwap(verts[a], p)) {
            auto &q = endRow(v, a, s, u, {b});
            if (q.any())
              fillrow(M, *f, mm(q, E), z);
          }
        });
      }
    }
    if (M.any())
      rows.push_back(std::move(M));
  };
  for (bool two : {false, true}) {
    if (two && n != 2)
      continue;
    for (bool special : {false, true}) {
      if (!n && special)
        continue;
      for (auto &h : back(t, two ? 1 : 0, false)) {
        int singles = n ? ((special ? 4 : 2) - (two ? 1 : n)) : 0;
        for (auto &u : back(h, singles, false))
          for (auto &s : back(u, special ? 0 : 4, false))
            if (allEven(s))
              emit(h, u, s, two);
      }
    }
  }
}

// Retain pure scalar profiles starting with a sextic or two quartics.
struct Terminal {
  map<int, int> offset;
  int n = 0;
  Mat data;
};
const Terminal &high(const Shape &t, bool six) {
  static map<pair<Shape, bool>, Terminal> memo;
  auto [it, fresh] = memo.try_emplace({t, six});
  auto &z = it->second;
  if (!fresh)
    return z;
  for (int c = 0; c < int(verts.size()); c++)
    if (dim(t, c) && group(verts[c])) {
      z.offset[c] = z.n;
      z.n += dim(t, c);
    }
  int k = degree(t), start = six ? 6 : 8;
  if (z.n == 0 || k < start)
    return z;
  if (k == start) {
    Shape a = six ? Shape() : Shape(1, 4);
    if (!horizontal(a, t))
      return z;
    Mat m(1, z.n);
    for (auto &[c, j] : z.offset) {
      auto dest = m.col(j, dim(t, c));
      sequences(t, c, a, {}, [&](const Step &p, int b, const Mat &E, int w) {
        int x = correlation(p, cyclic(six ? 6 : 4));
        if (!x)
          return;
        if (six)
          dest.plus(E, centre(x * w));
        else
          addmul(dest, first4(a, b, {}), E, centre(x * w));
      });
    }
    if (m.any())
      z.data = std::move(m);
    return z;
  }
  vector<Mat> rows;
  for (auto &a : back(t, 2, false)) {
    if (!info.count(a))
      continue;
    auto &src = high(a, six);
    if (!src.data.m)
      continue;
    Mat m(src.data.m, z.n);
    for (auto &[c, j] : z.offset) {
      auto dest = m.col(j, dim(t, c));
      sequences(t, c, a, {}, [&](const Step &p, int b, const Mat &E, int w) {
        int x = correlation(p, cyclic(2));
        if (x)
          addmul(dest, src.data.col(src.offset.at(b), dim(a, b)), E,
                 centre(x * w));
      });
    }
    if (m.any())
      rows.push_back(std::move(m));
  }
  if (!rows.empty()) {
    Mat M = rowStack(rows, z.n);
    Factor f{Mat(M)};
    Vec used(f.rows.begin(), f.rows.begin() + f.r);
    z.data = select_rows(M, used);
  }
  return z;
}
void terminalRows(vector<Mat> &rows, const Shape &t, const EndMap &sections,
                  int n) {
  for (bool six : {false, true}) {
    auto &f = high(t, six);
    if (!f.data.m)
      continue;
    Mat M(f.data.m, n);
    for (auto &[p, b] : sections) {
      int c = id.at(p.front());
      for (auto [j, w] : b->mix)
        M.col(j, b->n).plus(f.data.col(f.offset.at(c), b->n), w);
    }
    if (M.any())
      rows.push_back(std::move(M));
  }
}

Mat symbols(const Space &A, int minimum) {
  vector<Mat> rows;
  for (auto &[w, table] : A.places) {
    map<Step, map<Step, const Form *>> terms;
    for (auto &[key, f] : table)
      terms[key.first][key.second] = &f;
    for (auto &[q, sections] : terms) {
      auto &t = q.front();
      if (w.empty() && A.y >= minimum + 4)
        terminalRows(rows, t, sections, A.n);
      if (len(w) <= 2 && A.y >= minimum + 2)
        quartics(rows, t, sections, len(w), A.n);
      if ((len(w) == 0 || len(w) == 2) && allEven(t)) {
        Mat M(1, A.n);
        for (auto &[p, f] : sections) {
          auto &a = p.front();
          if (!group(a))
            continue;
          int j = len(w) ? correlation(p, {1, 2, 3, 0}) : 1;
          fillrow(M, *f, pairsOnly(t, id.at(a)), j);
        }
        if (M.any())
          rows.push_back(std::move(M));
      }
      if (len(w) == 1)
        for (int i : corners(t))
          if (allEven(drop(t, i))) {
            Mat M(1, A.n);
            for (auto &[p, f] : sections) {
              peel(t, id.at(p.front()), i, [&](const Shape &s, int a, View E) {
                if (!group(verts[a]))
                  return;
                int j =
                    correlation({verts[a], p.front(), p.back()}, {1, 2, 3, 0});
                if (j)
                  fillrow(M, *f, mm(pairsOnly(s, a), E), j);
              });
            }
            if (M.any())
              rows.push_back(std::move(M));
          }
      if (len(w) == 2)
        for (int i : corners(t))
          for (int k : corners(drop(t, i)))
            if (allEven(drop(drop(t, i), k))) {
              Mat M(1, A.n);
              for (auto &[p, f] : sections) {
                peel(t, id.at(p.front()), i,
                     [&](const Shape &s, int b, View E) {
                       peel(s, b, k, [&](const Shape &u, int a, View D) {
                         if (!group(verts[a]))
                           return;
                         int j =
                             correlation({verts[a], verts[b], p[0], p[1], p[2]},
                                         {1, 4, 5, 0, 3, 6, 7, 2});
                         if (j)
                           fillrow(M, *f, mm(mm(pairsOnly(u, a), D), E), j);
                       });
                     });
              }
              if (M.any())
                rows.push_back(std::move(M));
            }
    }
  }
  return rowStack(rows, A.n);
}
int main(int argc, char **argv) {
  P = atoi(argv[2]);
  readin(argv[1]);
  int y0 = atoi(argv[3]);
  for (int j = 4; j < argc; j++) {
    Shape t = shape(argv[j]);
    int n = degree(t);
    int d = max(y0, n - 3);
    if (sp && y0 == 12 && t == shape("IEB"))
      d = y0;
    Mat prev;
    for (int y = d; y <= n; y++) {
      Space A(t, y);
      Mat X(0, A.n);
      if (y < n) {
        Space B(t, y + 1);
        X = action(A, B, SPLIT);
      }
      if (y > d && X.m)
        assert(!mm(X, prev).any());
      string file = serial(t) + "-" + to_string(y);
      dump(file + ".split", X);
      int r = X.m ? Factor(Mat(X)).r : 0;
      int b = prev.n ? Factor(Mat(prev)).r : 0;
      if (!(y % 2) && n - y <= 3) {
        Mat z = symbols(A, y0);
        dump(file + ".rows", z);
        Mat check = (y > d && z.m) ? mm(z, prev) : Mat();
        if (check.any())
          cerr << "fail " << serial(t) << " " << y << " "
               << Factor(Mat(check)).r << endl;
        assert(!check.any());
        vector<Mat> m{X, z};
        auto rr = Factor(rowStack(m, A.n)).r;
        cout << "symbol " << serial(t) << " " << y << " " << A.n << " " << b
             << " " << r << " " << A.n - b - r << " " << rr - r << " "
             << A.n - b - rr << " " << z.m << " cpu " << now() << " rss "
             << resident() << endl;
      }
      cout << "image " << serial(t) << " " << y << " " << A.n << " " << X.m
           << " " << r << " cpu " << now() << " rss " << resident() << endl;
      prev = std::move(X);
    }
  }
}
