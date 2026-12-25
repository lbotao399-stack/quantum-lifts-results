#include "core.hpp"
#include "disk.hpp"
struct PathValue {
  int index, j, f;
};
vector<PathValue> term[20][4][4];
int cgout[22][2][22][46][3];
int code1[92], dummy[20], loopid[20];
bool traceone;
long calls;
size_t entries;
void readall() {
  input("local.tab");
  ifstream f("inter.tab");
  int a, b, c, d, i, j, k, z;
  while ((f >> a) && a != -1) {
    f >> b >> c >> d >> i >> j >> k;
    cgout[a][b][c][d][j] = centre(k);
  }
  while ((f >> a) && a != -1) {
    f >> i >> j >> b >> c >> z;
    term[a][i][j].push_back({b, c, centre(z)});
  }
  ifstream g("scalar.tab");
  int n;
  g >> k >> n;
  assert(k == P);
  for (int h = 0; h < n; h++) {
    g >> i;
    int a = code1[i] = 90 + h;
    assert(a < 126);
    auto &q = G[a];
    g >> q.k >> q.name >> q.spin >> q.p;
    dummy[q.k] = a;
  }
  for (auto i : basic)
    if (G[i].name == 'L')
      loopid[G[i].k] = i;
}
inline int opens(const Shape &w) {
  int n = 0;
  for (int i : w)
    n += G[i].name != 'L';
  return n;
}
inline int legs(const Shape &w) {
  int n = 0;
  for (int i : w)
    n += G[i].p;
  return n;
}
using Variable = tuple<Shape, Part, Shape, int>;
map<Variable, Mat> memo;
int ncuts;
const Mat &calculate(const Shape &w, const Part &t, const Shape &v, int j);
struct Process {
  Shape w;
  Part s;
  int m, basecuts, normal, limit, marked;
  map<tuple<Shape, State, int, int, int>, Mat> tmp;
  Process(Shape w, Part s, int n, int q, int u)
      : w(w), s(s), m(n), basecuts(opens(w)), normal(q), limit(u),
        marked(legs(w)) {}
  // x,y are the path endpoints, h counts already-accounted-for
  // pieces of a circle.  The value 0 denotes an open path.
  const Mat &grow(const Shape &v, const State &t, int x, int y, int h) {
    auto [it, fresh] = tmp.try_emplace({v, t, x, y, h});
    auto &Z = it->second;
    if (!fresh)
      return Z;
    int k = degree(t.s) - degree(s), a = opens(v) - basecuts;
    if (!k || a < 1 || a + h > ncuts + 1 || len(v) <= len(w))
      return Z;
    if (t.j > len(v))
      return Z;
    int b = legs(v) - (x == 3) - (y == 3);
    if (b < 0 || marked - b < 0 || marked - b > 1)
      return Z;
    int M = basecuts - marked - (a - 1) + 1 - (x & 1) - (y & 1);
    if (abs(M) > t.j)
      return Z;
    int dim = basis(v, t).n;
    if (!dim || !m)
      return Z;
    int prev = 0;
    for (int i : v)
      if (i != prev) {
        prev = i;
        int r = G[i].k;
        if (r > k)
          break;
        if (G[i].name == 'L')
          continue;
        for (auto &[ell, z, q] : term[r][r == k ? x : 1][y]) {
          if (ell != i)
            continue;
          int coef = centre(q * sign(odd(i) * after(v, i)));
          int M0 = M - (J(i) - z);
          auto u = remove_one(v, i);

          // Do not clear transfer frames while recursing.
          auto &B = expose(v, t, i);
          for (auto &[c, F] : B) {
            if (c.j < abs(M0) || !horizontal(s, c.s))
              continue;
            int f = centre(coef * cgout[c.j][J(i)][t.j][t.j - M][z]);
            if (!f)
              continue;
            if (k == r && h)
              f = centre(f * normal * inv(h));
            if (k > r)
              f = centre(f * cutfactor({s, 0}, {c.s, 0}, {t.s, 0}, dummy[k - r],
                                       dummy[r], dummy[k]));
            if (!f)
              continue;
            const Mat &X = k == r ? calculate(w, s, u, c.j)
                                  : grow(u, c, x, 1, h ? h + 1 : 0);
            if (!X.n)
              continue;
            assert(X.n == m && X.m == F.n);
            if (!Z.n)
              Z = Mat(dim, m);
            if (F.D.m)
              addmul(Z, F.D, X, f);
            else
              Z.row(F.p, F.n).plus(X, f);
          }
        }
      }
    if (Z.n && !Z.any())
      Z.clear();
    return Z;
  }
};
void addframe(Mat &A, View B, const Edge &z, int f) {
  if (!f || !B.n)
    return;
  if (!z.E.m)
    A.col(z.p, z.n).plus(B, f);
  else
    addmul(A, B, z.E, f);
}
const Mat &calculate(const Shape &w, const Part &t, const Shape &v, int j) {
  auto [it, fresh] = memo.try_emplace({w, t, v, j});
  Mat &C = it->second;
  if (!fresh)
    return C;
  calls++;
  int p = legs(w), b = p - legs(v);
  if (b < 0 || b > 1 || len(v) < len(w))
    return C;
  int n = opens(w), l = opens(v) - n;
  if (l < 0 || l > ncuts || abs(n - p - l) > j || j > len(v))
    return C;
  if (w.empty()) {
    if (v.empty() && !j) {
      assert(!len(t));
      C = eye(1);
    }
    return C;
  }
  State u{t, j}, a{t, 0};
  int row = basis(v, u).n, col = basis(w, a).n;
  if (!row || !col)
    return C;
  int i = w.back();
  int k = widthw(i);
  char tag = G[i].name;
  auto r = remove_one(w, i);
  int nx = 0, ny = tag == 'A' ? 0 : 3;
  if (tag == 'C')
    nx = 3;
  for (auto &[s, e] : expose(w, a, i)) {
    assert(!s.j);
    auto add = [&](View B, int f) {
      if (!B.n || !f)
        return;
      assert(B.m == row && B.n == e.n);
      if (!C.n)
        C = Mat(row, col);
      addframe(C, B, e, f);
    };
    Process y(r, s.s, e.n, k, ncuts);
    if (tag == 'L') {
      if (multiplicity(v, loopid[k])) {
        int id = loopid[k];
        auto q = remove_one(v, id);
        auto &p = expose(v, u, id);
        auto it = p.find({s.s, j});
        if (it != p.end()) {
          auto &z = it->second;
          auto &M = calculate(r, s.s, q, j);
          if (M.n) {
            Mat K(row, e.n);
            if (z.D.m)
              K = mm(z.D, M);
            else
              K.row(z.p, z.n).assign(M);
            add(K, 1);
          }
        }
      }
      add(y.grow(v, u, 1, 1, 1), 1);
    } else {
      add(y.grow(v, u, nx, ny, 0), 1);
      if (b == 1 && G[i].p) {
        int f = sign(p - G[i].p);
        if (tag == 'C')
          add(y.grow(v, u, 1, 3, 0), 2 * f);
        if (tag == 'B')
          add(y.grow(v, u, 0, 1, 0), f);
      }
    }
  }
  if (C.n && !C.any())
    C.clear();
  entries += C.size();
  return C;
}
Mat expand(const Shape &t, int p, string dir, string suffix = "") {
  Plane A, B;
  directory = dir + "1" + suffix;
  A.read(t, p + 1);
  directory = dir + "2" + suffix;
  B.read(t, p);
  if (!A.h() || !B.h())
    return Mat(B.h(), A.h());
  double start = now();
  Mat M(B.h(), A.h());
  int count1 = 0, count2 = 0;
  entries = 0;
  calls = 0;
  for (auto &[r, z] : A.w) {
    auto R = A.R.row(z.x, z.n);
    if (!R.any())
      continue;
    Shape w = r;
    for (auto &x : w)
      x = code1[int(x)];
    assert(z.n == basis(w, {t, 0}).n);
    int touched = 0;
    for (auto &[v, y] : B.w) {
      auto L = B.L.col(y.x, y.n);
      if (!L.any())
        continue;
      if (entries > (256ull << 20)) {
        memo.clear();
        entries = 0;
      }
      if (toolBytes > (256ull << 20))
        clear_tools();
      if (basisBytes > (384ull << 20))
        clear_frames();
      auto &H = calculate(w, t, v, 0);
      if (H.n) {
        touched++;
        if (z.n * L.m < y.n * R.n)
          addmul(M, mm(L, H), R);
        else
          addmul(M, L, mm(H, R));
      }
      count2++;
    }
    count1++;
    if (traceone)
      printf("src %s %d rows%d cumulative %d pairs%d states%ld bytes%zu tools "
             "%zu time %.4f\n",
             disp(w).c_str(), z.n, touched, count1, count2, calls, entries,
             toolBytes, now() - start);
  }
  memo.clear();
  clear_frames();
  if (!suffix.empty())
    return M;
  int rank = Factor(Mat(M)).r;
  printf("cross %s %d %d %d %d pairs %d %d states %ld bytes %zu cpu %.4f total "
         "%.4f mem %ld\n",
         serial(t).c_str(), p, A.h(), B.h(), rank, count1, count2, calls,
         entries, now() - start, now(), resident());
  return M;
}
// Check the chain identity on the full multiplicity spaces before elimination.
void check(const Shape &t, string dir) {
  Mat prev;
  int tested = 0;
  for (int p = 0; p <= degree(t) - 9; p++) {
    auto M = expand(t, p, dir, "-raw");
    directory = dir + "1-raw";
    auto A = File(fname(t, p, "delta"), false).matrix();
    auto X = mm(M, A);
    if (p) {
      directory = dir + "2-raw";
      auto B = File(fname(t, p - 1, "delta"), false).matrix();
      addmul(X, B, prev, 1);
    }
    tested += X.size();
    if (X.any())
      cerr << "failed total square " << serial(t) << " " << p << endl;
    assert(!X.any());
    prev = std::move(M);
  }
  printf("chain %s %d\n", serial(t).c_str(), tested);
}
int main(int argc, char **argv) {
  setvbuf(stdout, nullptr, _IOLBF, 0);
  assert(argc > 3);
  readall();
  traceone = getenv("DETAIL");
  ncuts = atoi(argv[1]);
  if (getenv("CHAIN")) {
    for (int i = 3; i < argc; i++)
      check(part(argv[i]), argv[2]);
    return 0;
  }
  for (int i = 3; i < argc; i += 2)
    expand(part(argv[i]), atoi(argv[i + 1]), argv[2]);
}
