// clang-format off
#include "slots.cpp"
#include "solve.cpp"
#include "split.cpp"
#include <random>
#include <fstream>
// clang-format on
void solve_open(View U, View D) { solve(U, D, false, false); }
using Link = tuple<int, int, int>;
Vec W;
map<Link, pair<Mat, Mat>> arrows;
void import_zero() {
  ifstream f("z." + to_string(P));
  int p, n, i, j, h;
  assert(f >> p >> n && p == P && n == int(nodes.size()));
  W.resize(n);
  for (auto &v : W)
    assert(f >> v && v > 0);
  while (f >> i >> j >> h) {
    Mat x(W[i], W[j]), y(W[i], W[j]);
    for (Mat *v : {&x, &y})
      for (auto &z : v->buf) {
        int a;
        assert(f >> a);
        z = centre(a);
      }
    assert(arrows.emplace(Link{i, j, h}, make_pair(std::move(x), std::move(y)))
               .second);
  }
  assert(f.eof());
}
// A test is a linear combination of Taylor components, using a single
// Cartan covector per letter. Its coefficients never depend on the
// intermediate colour label, the multiplicity index or the input cycle.
struct Diagonal {
  Paths &p;
  int y;
  Vec weights;
  map<Key, Mat> H;
  map<TailKey, Mat> T;
  map<pair<Shape, Shape>, int> g;
  mt19937 rng;
  Diagonal(Paths &q, int size, int seed)
      : p(q), y(size), weights(y + 1), rng(seed) {
    for (auto &v : weights)
      v = centre(rng() % P);
  }
  Mat choose(int a, int b, int h, int pos) {
    auto &[x, z] = arrows.at({a, b, h});
    Mat r(x);
    r.view().plus(z, weights.at(pos));
    return r;
  }
  // Keep the same tableau branch for all colour paths.
  const Mat &prefix(const Shape &s, int a) {
    auto [it, fresh] = H.try_emplace({s, a});
    Mat &v = it->second;
    if (!fresh)
      return v;
    if (!s.size()) {
      assert(!a && dim(s, a) == 1 && W[a] == 1);
      v = eye(1);
      return v;
    }
    int i = corners(s).front();
    auto u = drop(s, i);
    auto &idx = index1(u, a);
    Mat X(idx.size, W[a]);
    for (auto [b, h, x, n] : idx.choices)
      addmul(X.row(x, n), prefix(u, b), choose(b, a, h, degree(s)));
    v = mm(tr(one(s, a, i)->E), X);
    return v;
  }
  // Pull through the full equal-letter embeddings, including mixed tails.
  const Mat &rest(const Shape &s, int a, const Shape &w) {
    auto [it, fresh] = T.try_emplace(TailKey{s, a, w});
    Mat &v = it->second;
    if (!fresh)
      return v;
    if (w.empty()) {
      assert(s == p.t && a == p.goal && W[a] == 1);
      v = eye(1);
      return v;
    }
    v = Mat(W[a], p.rest(s, a, w).n);
    for (auto &[head, J] : p.pull(s, a, w, w[0])) {
      auto &[u, b, h] = head;
      auto [k, added] = g.try_emplace({s, u}, 0);
      if (added)
        k->second = centre(1 + rng() % (P - 1));
      if (J.E.any())
        addmul(v, mm(choose(a, b, h, y - len(w) + 1), rest(u, b, w.substr(1))),
               J.E, k->second);
    }
    return v;
  }
  Matrices evaluate() {
    auto out = zeros(p.spaces(y), 1);
    for (auto &[w, X] : out) {
      for (auto &[key, A] : p.layout(w).entry) {
        auto &[s, a] = key;
        // A single prefix has only two Cartan colours.
        if (len(s) > 2)
          continue;
        auto &D = prefix(s, a);
        assert(D.m == A.n);
        if (!D.any())
          continue;
        Mat M = mm(D, rest(s, a, w));
        assert(M.size() == A.size());
        copy(M.buf.begin(), M.buf.end(), X[A.x]);
      }
    }
    return out;
  }
};
int main(int argc, char **argv) {
  setvbuf(stdout, nullptr, _IOLBF, 0);
  assert(argc == 4);
  read_tables("table");
  import_zero();
  Shape t = argv[1];
  for (char &v : t)
    v -= 64;
  int y = atoi(argv[2]), b = atoi(argv[3]);
  assert(y >= 1 && y <= 9 && (b == 0 || b == 1));
  Paths p(t, b);
  Splits op(p);
  auto lo = p.spaces(y - 1), mid = p.spaces(y);
  ifstream in(serial(t) + ".seed", ios::binary);
  int n;
  assert(in.read((char *)&n, 4) && n > 0);
  auto X = zeros(mid, n);
  for (auto &[w, V] : X)
    assert(in.read((char *)V[0], V.size()));
  assert(in.peek() == EOF);
  assert(in.peek() == EOF);
  for (int k = 0; k < 3; k++) {
    auto test = Diagonal(p, y, 601 + k).evaluate();
    Mat val(1, n);
    int nz = 0;
    for (auto &[w, z] : test) {
      addmul(val, tr(z), X.at(w));
      nz += z.any();
    }
    printf("case %d %s y%d sign%d active %d pairing", k, serial(t).c_str(), y,
           b, nz);
    for (auto v : val.buf)
      printf(" %d", int(v));
    printf("\n");
    auto r = zeros(lo, 1);
    for (auto &[s, A] : r)
      for (auto &v : targets(s))
        if (mid.count(v))
          op.apply(s, v, test.at(v), A, true);
    for (auto &[s, A] : r)
      if (A.any()) {
        printf("failed %s\n", serial(s).c_str());
        abort();
      }
    printf("verified on %d inputs\n", size_of(lo));
  }
}
