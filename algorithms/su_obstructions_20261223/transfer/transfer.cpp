#include "closepanel.hpp"
#include "slots.cpp"
#include "solve.cpp"
#include "split.cpp"
#include <fstream>
#include <random>
void solve_open(View U, View D) { solve(U, D, false, false); }
using PathsState = map<Shape, int>;
#include "exchange.hpp"
struct Transfer {
  Paths &p;
  map<tuple<Shape, Shape, Shape, bool>, map<Shape, int>> cache;
  const map<Shape, int> &steps(const Shape &s, const Shape &x, const Shape &z,
                               bool singleton) {
    auto [it, fresh] = cache.try_emplace({s, x, z, singleton});
    auto &M = it->second;
    if (!fresh)
      return M;
    int i = singleton ? degree(z) - degree(x) : degree(x) - degree(s);
    int j = singleton ? 1 : degree(z) - degree(x);
    int u = singleton ? min(2, i - 1) : i - 1;
    PathsState data = input_state(lift(s, x, z, true, true));
    int factor = i * (i - 1);
    if (!singleton) {
      for (int k = i - 1; k < i + j - 1; k++)
        adjacent(data, s, k);
      factor *= sign(i - 2);
    } else if (i == 2) {
      adjacent(data, s, 0);
    } else
      for (int k = i - 1; k > 0; k--)
        adjacent(data, s, k);
    for (auto &t : grow(s, z, u))
      if (vertical(t, z)) {
        int m = coeff(data, lift(s, t, z, true, true), false);
        if (m)
          M[t] = centre(m * factor);
      }
    return M;
  }
  void move(const Shape &s, int a, const Shape &r, int i, int j, int f,
            const map<Head, Panel> &all, const Shape &target, View Y, int width,
            int offset = 0) {
    bool singleton = j == 1;
    bool flip = singleton && i == 2;
    int u = singleton ? min(2, i - 1) : i - 1, v = i + j - u;
    int n = dim(s, a), cols = n * width;
    auto &high = p.layout(target).entry;
    if (u > 1 && !high.count({s, a}))
      return;
    map<Head, Panel> parts;
    for (auto &[one, sec] : all) {
      auto &[x, b, h] = one;
      for (auto &[two, F] : sec) {
        auto &[z, c, l] = two;
        for (auto &[q, w] : steps(s, x, z, singleton)) {
          auto add = [&](int d, int t, int k, int coef) {
            if (!coef || (u == 1 && !high.count({q, d})))
              return;
            sum_into(parts[{q, d, t}][{z, c, k}], F,
                     centre(int(centre(w * f)) * coef));
          };
          if (!flip)
            add(b, h, l, 1);
          else {
            auto &local = links[a][c];
            int col = local.find(b, h, l);
            for (int k = 0; k < local.T.m; k++)
              if (local.T[k][col]) {
                auto [d, t, m] = local.steps[k];
                add(d, t, m, local.T[k][col]);
              }
          }
        }
      }
    }
    Panel outer;
    Shape w2 = add_one(r, v);
    for (auto &[key, B] : parts) {
      auto &[q, d, t] = key;
      auto D = fold_edge(p, q, d, w2, v, B, cols);
      B.clear();
      if (!D.any())
        continue;
      if (u == 1) {
        auto h = high.at({q, d});
        assert(D.m == h.h);
        auto one0 = one(q, d, which(s, q));
        Mat A(n, h.h * width);
        for (int k = 0; k < n; k++)
          View{A[k], h.h, width, width}.assign(D.col(k * width, width));
        if (Y.n == width)
          addmul(View{Y[h.x], h.n, h.h * width, h.h * width},
                 single(one0, s, a, d, t), A);
        else {
          Mat Z = mm(single(one0, s, a, d, t), A);
          Y.sub(h.x, offset, h.size(), width)
              .plus(View{Z[0], h.size(), width, width});
        }
      } else
        outer.emplace(key, std::move(D));
    }
    if (u > 1 && !outer.empty()) {
      auto h = high.at({s, a});
      auto A = fold_edge(p, s, a, target, u, outer, cols);
      assert(A.m == h.h && h.n == n);
      for (int k = 0; k < n; ++k)
        Y.sub(h.x + k * h.h, offset, h.h, width).plus(A.col(k * width, width));
    }
  }
  void run(const Matrices &input, Matrices &ans, int Y) {
    for (auto &[w, X] : input) {
      if (!X.any())
        continue;
      int diagonal = 0;
      for (int l : w)
        diagonal += l * (l - 1);
      ans.at(w).view().plus(X, diagonal);
      const auto &layout = p.layout(w).entry;
      for (int i = 2; i <= len(p.t); i++)
        if (multiplicity(w, i)) {
          for (int j = 1; j < len(p.t); j++) {
            Shape rem = remove_one(w, i);
            int count = multiplicity(w, i) *
                        (j == 1 ? Y - len(w) : multiplicity(rem, j));
            if (!count)
              continue;
            int sg = passed(w, i) * (i - 1);
            if (j != 1) {
              sg += passed(rem, j) * (j - 1);
              rem = remove_one(rem, j);
            }
            int u = j == 1 ? min(2, i - 1) : i - 1, v = i + j - u;
            auto w2 = add_one(rem, v);
            auto target = u > 1 ? add_one(w2, u) : w2;
            if (!ans.count(target))
              continue;
            if (u > 1)
              sg += passed(target, u) * (u - 1);
            sg += passed(w2, v) * (v - 1);
            int f = count * sign(sg);
            auto &dst = ans.at(target);
            if (getenv("DETAIL"))
              printf("transfer %s %d -> %d %s t%.1f mem%zu\n",
                     serial(w).c_str(), i, j, serial(target).c_str(), now(),
                     active_bytes >> 20);
            for (auto &[key, H] : layout) {
              auto &[q, b] = key;
              if (!X.row(H.x, H.size()).any())
                continue;
              if (j > 1 && u > 1 && !p.layout(target).entry.count(key))
                continue;
              for (int offset = 0; offset < X.n;) {
                int width = min(X.n - offset, max(1, 8000000 / H.size()));
                Mat A(H.h, H.n * width);
                for (int t = 0; t < H.n; t++)
                  A.col(t * width, width)
                      .assign(X.sub(H.x + t * H.h, offset, H.h, width));
                auto first = expand_edge(p, q, b, w, i, A);
                A.clear();
                if (j == 1) {
                  // The chosen singleton was the last entry of the symmetric
                  // prefix.
                  for (int t : corners(q)) {
                    auto s = drop(q, t);
                    auto pre = one(q, b, t);
                    int c = centre(centre(f) * centre(ntab(s) * inv(ntab(q))));
                    for (auto [a, h, start, n] : index1(s, b).choices) {
                      if (u > 1 && !p.layout(target).entry.count({s, a}))
                        continue;
                      map<Head, Panel> exposed;
                      auto &Q = exposed[{q, b, h}];
                      for (auto &[tail, W] : first) {
                        Mat T(H.n, W.m * width);
                        for (int l = 0; l < H.n; l++)
                          View{T[l], W.m, width, width}.assign(
                              W.col(l * width, width));
                        Mat B = mm(pre->E.row(start, n), T);
                        if (!B.any())
                          continue;
                        Mat D(W.m, n * width);
                        for (int k = 0; k < n; k++)
                          D.col(k * width, width)
                              .assign(View{B[k], W.m, width, width});
                        Q.emplace(tail, std::move(D));
                      }
                      move(s, a, rem, i, j, c, exposed, target, dst, width,
                           offset);
                    }
                  }
                } else {
                  map<Head, Panel> exposed;
                  for (auto &[tail, W] : first) {
                    auto &[x, c, h] = tail;
                    exposed.emplace(
                        tail, expand_edge(p, x, c, remove_one(w, i), j, W));
                    W.clear();
                  }
                  move(q, b, rem, i, j, f, exposed, target, dst, width, offset);
                }
                offset += width;
              }
              if (active_bytes > (size_t(1750) << 20))
                for (auto &[_, z] : p.parts)
                  z.tools.clear();
            }
          }
        }
    }
  }
};
static Matrices delta(Splits &q, const Matrices &x, int y) {
  auto hi = q.paths.spaces(y + 1);
  auto r = zeros(hi, x.begin()->second.n);
  for (auto &[w, z] : x)
    if (z.any())
      for (auto &l : targets(w))
        if (hi.count(l)) {
          if (w == add_one(l, 2))
            pair_panel(q, w, l, z, r.at(l));
          else
            q.apply(w, l, z, r.at(l), false);
          if (active_bytes > (size_t(1520) << 20))
            for (auto &[_, a] : q.paths.parts)
              a.tools.clear();
        }
  return r;
}
static Matrices applyTL(Transfer &a, int y, const Matrices &x) {
  auto z = zeros(a.p.spaces(y), x.begin()->second.n);
  a.run(x, z, y);
  return z;
}
int main(int argc, char **argv) {
  setvbuf(stdout, nullptr, _IOLBF, 0);
  read_tables("table");
  frame_cap = 110ull << 20;
  if (argc == 1) {
    mt19937 rng(4511);
    long total = 0;
    for (auto shape : vector<Shape>{{3, 2, 1},
                                    {3, 3, 3},
                                    {3, 3, 2, 1},
                                    {4, 3, 2, 2},
                                    {4, 4, 3, 2},
                                    {5, 4, 3, 2}})
      for (int b = 0; b < 2; b++) {
        Paths p(shape, b);
        Transfer a{p};
        Splits Q(p);
        long start = total;
        for (int y = 3; y < degree(shape); y++) {
          auto x = zeros(p.spaces(y), 3);
          if (!size_of(p.spaces(y)) || !size_of(p.spaces(y + 1)))
            continue;
          for (auto &[w, A] : x)
            for (auto &v : A.buf)
              v = centre(rng() % P);
          auto u = delta(Q, applyTL(a, y, x), y);
          auto v = applyTL(a, y + 1, delta(Q, x, y));
          for (auto &[w, A] : u) {
            A.view().plus(v[w], -1);
            total += A.size();
            if (A.any())
              printf("failure %s b%d y%d %s\n", serial(shape).c_str(), b, y,
                     serial(w).c_str());
            assert(!A.any());
          }
        }
        printf("test %s %d equations %ld mem%zu t%.2f\n", serial(shape).c_str(),
               b, total - start, active_bytes >> 20, now());
      }
    printf("total %ld\n", total);
    return 0;
  }
  assert(argc == 6);
  Shape w = argv[1];
  for (auto &v : w)
    v -= 64;
  Paths p(w, atoi(argv[2]));
  Transfer a{p};
  Splits Q(p);
  int y = atoi(argv[3]), k = atoi(argv[4]), count = atoi(argv[5]);
  ifstream input("solution.bin", ios::binary);
  if (getenv("IMAGES")) {
    assert((y == 13 && (count == 3 || count == 4)) ||
           (y == 14 && (count == 6 || count == 8)));
    auto x = zeros(p.spaces(y), count);
    ifstream images("first.bin", ios::binary);
    assert(images);
    for (auto &[w, M] : x)
      assert(images.read((char *)M[0], M.size()));
    assert(images.peek() == EOF);
    auto v = applyTL(a, y, x);
    ofstream out("augmented.bin", ios::binary);
    for (auto &[w, M] : x) {
      Mat A = hcat(M, v.at(w));
      assert(out.write((char *)A[0], A.size()));
    }
    out.close();
    assert(out);
    printf("combined %d x %d at %.2f\n", size_of(p.spaces(y)), 2 * count,
           now());
    return 0;
  }
  int h;
  assert(input.read((char *)&h, 4) && h == k);
  Mat R(count, k);
  if (count)
    assert(input.read((char *)R[0], R.size()));
  Factor F(std::move(R));
  printf("projected rank %d\n", F.r);
  Mat Z = F.kernel();
  assert(Z.n == k - F.r);
  if (count == 8) {
    assert(k == 19 && F.r == 6 && Z.n == 13);
  }
  auto x = zeros(p.spaces(y), Z.n);
  for (auto &[w, M] : x) {
    Mat A(M.m, k);
    assert(input.read((char *)A[0], A.size()));
    addmul(M, A, Z);
  }
  assert(input.peek() == EOF);
  printf("loaded %d %.2f\n", size_of(p.spaces(y)), now());
  auto v = applyTL(a, y, x);
  x.clear();
  printf("complete on %d columns at %.3f\n", Z.n, now());
  ofstream result("translated.bin", ios::binary);
  for (auto &[w, M] : v)
    assert(result.write((char *)M[0], M.size()));
  result.close();
  assert(result);
  auto r = delta(Q, v, y);
  for (auto &[w, M] : r) {
    if (M.any())
      printf("failed %s\n", serial(w).c_str());
    assert(!M.any());
  }
  printf("closed %d * %d at %.3f\n", size_of(p.spaces(y + 1)), Z.n, now());
}
