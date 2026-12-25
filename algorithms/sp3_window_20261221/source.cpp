#include "core.hpp"
bool visual, verbose;
int family;
struct Pane {
  int x = 0, n = 0;
  Mat E, D;
};
Mat stacked(View A, View B) {
  assert(A.n == B.n);
  Mat r(A.m + B.m, A.n);
  r.row(0, A.m).assign(A);
  r.row(A.m, B.m).assign(B);
  return r;
}
Mat twist(State t, const Words &v, const Words &w) {
  Mat M(dim(w), dim(v));
  State l{t.s, 1};
  for (auto &[b, x] : v)
    transitions(b, 4, [&](const Rule &r, const Shape &q) {
      auto k = w.find(q);
      if (k == w.end())
        return;
      Pos a = k->second;
      int f = dsign(b, r);
      auto &X = expose(b, l, r.i), &Y = expose(q, t, r.a);
      for (auto &[s, g] : X) {
        auto it = Y.find(s);
        if (it == Y.end())
          continue;
        auto &z = it->second;
        Edge id;
        id.n = id.dim = z.n;
        pairadd(M.sub(a.x, x.x, a.n, x.n), z, id, g, f);
      }
    });
  return M;
}
struct Frame {
  State t;
  int p, n = 0;
  Grade g;
  map<Signature, Pane> f;
  Frame(State t, int p) : t(t), p(p), g(grade(t, p)) {
    for (auto &[q, w] : g) {
      Pane &b = f[q];
      b.x = n;
      int m = dim(w);
      if (!p) {
        n += b.n = m;
        continue;
      }
      auto v = shadow(t, w, 1);
      auto A = assemble(t, w, v, 1);
      auto X = assemble(t, v, w, 3);
      if (family == 1) {
        Factor F(std::move(A));
        b.E = F.kernel();
        b.n = b.E.n;
        if (b.n) {

          auto E = Factor(hcat(X, b.E));
          assert(E.r == m);
          b.D = Mat(m, b.n);
          int j = 0;
          for (int i = 0; i < m; i++)
            if (E.cols[i] >= X.n)
              b.D[i][j++] = 1;
          assert(j == b.n);
          b.D = tr(E.dual(Mat(0, b.n), b.D));
        }
      } else {
        auto u = shadow(t, w, 2);
        auto B = assemble(t, w, u, 2);
        auto Z = tr(stacked(A, B));
        Factor F(tr(Z));
        b.E = F.kernel();
        b.n = b.E.n;
        if (!b.n)
          continue;
        Words m1;
        for (auto &[s, a] : u) {
          Shape st = s;
          assert(st.back() == 118);
          st.pop_back();
          m1[st];
        }
        assign(m1, State{t.s, 1});
        Mat Y = twist(t, m1, w);
        auto N = hcat(X, Y);
        Factor E(tr(N));
        auto C = E.kernel();
        if (C.n != b.n)
          cerr << "wrong null " << C.n << " vs " << b.n << " at " << label(t)
               << " p" << p << " " << serial(q.first) << " " << serial(q.second)
               << " dim " << m << " S " << A.m << " " << B.m << " inv " << N.n
               << "\n";
        assert(C.n == b.n);
        auto R = tr(C);
        auto M = mm(R, b.E);
        b.D = mm(invert(std::move(M)), R);
        if (visual) {
          assert(!mm(b.D, N).any());
          assert(!mm(A, b.E).any());
          assert(!mm(B, b.E).any());
        }
      }
      if (b.n)
        assert(mm(b.D, b.E).view().isId());
      n += b.n;
    }
  }
};
Mat differential(Frame &a, Frame &b) {
  Mat H(b.n, a.n);
  for (auto &[q, x] : a.g) {
    auto &z = a.f.at(q);
    if (!z.n)
      continue;
    set<Signature> reached;
    for (auto &[w, e] : x)
      transitions(w, 0, [&](const Rule &r, const Shape &s) {
        reached.insert(packet(s));
      });
    for (auto &k : reached) {
      if (!b.g.count(k))
        continue;
      auto &l = b.f.at(k);
      if (!l.n)
        continue;
      auto A = assemble(a.t, x, b.g.at(k), 0);
      if (!A.any())
        continue;
      auto Y = a.p ? mm(A, z.E) : std::move(A);
      auto R = mm(l.D, Y);
      H.sub(l.x, z.x, l.n, z.n).assign(R);
      if (visual && family == 2) {
        auto v = shadow(b.t, b.g.at(k), 1);
        Mat S = assemble(b.t, b.g.at(k), v, 1);
        assert(!mm(S, Y).any());
      }
    }
  }
  return H;
}

#include "disk.hpp"
bool detail, verify;
Vec indices(const Words &small, const Words &raw) {
  Vec v(dim(small));
  for (auto &[w, x] : small) {
    auto &y = raw.at(w);
    assert(x.n == y.n);
    for (int i = 0; i < x.n; i++)
      v[x.x + i] = y.x + i;
  }
  return v;
}
void framepart(const Frame &a, const Words &raw, const Vec &pick,
               vector<Piece> &out, bool up) {
  int used = 0;
  for (auto &[q, x] : a.g) {
    auto &b = a.f.at(q);
    Vec u, v;
    int h = b.n;
    for (int i = 0; i < int(pick.size()); i++) {
      int j = pick[i] - b.x;
      if (0 <= j && j < h) {
        u.push_back(i);
        v.push_back(j);
      }
    }
    if (!u.size())
      continue;
    auto w = indices(x, raw);
    bool ident = a.p == 0;
    used += u.size();
    out.push_back(
        {std::move(u), ident ? v : std::move(w),
         ident ? Mat() : (up ? select_cols(b.E, v) : select_rows(b.D, v))});
    if (ident)
      for (auto &j : out.back().raw)
        j = w[j];
  }
  assert(used == int(pick.size()));
}
void lift(const Frame &a, const Part &t, View R, View L) {
  Plane X;
  X.w = flatten(a.g);
  int n = dim(X.w);
  X.R = Mat(n, R.n);
  X.L = Mat(R.n, n);
  assert(R.m == a.n && L.m == R.n && L.n == R.m);
  if (R.n) {
    for (auto &[q, x] : a.g) {
      auto &b = a.f.at(q);
      int h = b.n;
      if (!h)
        continue;
      Vec ix = indices(x, X.w);
      auto r = R.row(b.x, h), l = L.col(b.x, h);
      if (a.p == 0) {
        placeRows(X.R, ix, r);
        placeCols(X.L, ix, l);
      } else {
        auto v = mm(b.E, r), u = mm(l, b.D);
        placeRows(X.R, ix, v);
        placeCols(X.L, ix, u);
      }
    }
    assert(mm(X.L, X.R).view().isId());
  }
  X.save(t, a.p);
}
void solvebase(State t) {
  int k = degree(t.s) - threshold;
  double start = now();
  Frame a(t, 0);
  Factor prev(Mat(a.n, 0));
  Mat old(a.n, 0);
  Vec e;
  for (int p = 0; p <= k; p++) {
    double q = now();
    Frame b(t, p + 1);
    double r = now();
    Mat A = differential(a, b);
    double s = now();
    assert(A.n == old.m);
    if (old.n)
      assert(!mm(A, old).any());
    Vec take(prev.rows.begin() + prev.r, prev.rows.end());
    Factor cur{select_cols(A, take)};
    if (P == 239) {
      // Independent rank with the entire incoming image left in place.
      assert(Factor(tr(A)).r == cur.r);
    }
    int h = a.n - prev.r - cur.r;
    assert(h >= 0);
    Mat R(a.n, h);
    placeRows(R, take, cur.kernel());
    Mat seed(int(take.size()), h);
    for (int i = 0; i < h; i++)
      seed[cur.free[i]][i] = 1;
    Mat L = tr(prev.dual(seed, Mat(prev.r, h)));
    assert(!mm(L, old).any() && !mm(A, R).any() && mm(L, R).view().isId());
    old.clear();
    prev.A.clear();
    lift(a, t.s, R, L);
    if (verify && p <= degree(t.s) - 9 + (family == 1)) {
      auto orig = directory;
      directory = orig + "-raw";
      filesystem::create_directories(directory);
      Mat X = eye(a.n);
      lift(a, t.s, X, X);
      File out(fname(t.s, p, "delta"), true);
      out.write(A);
      directory = orig;
    }
    e.push_back(a.n);
    e.push_back(cur.r);
    e.push_back(h);
    double w = now();
    if (p < k && family == 1 && !getenv("NOSECTION")) {
      Section z;
      auto src = flatten(a.g), dst = flatten(b.g);
      z.n = dim(src);
      z.m = dim(dst);
      Vec rows(cur.rows.begin(), cur.rows.begin() + cur.r), cols;
      for (auto i : cur.cols)
        cols.push_back(take[i]);
      framepart(a, src, cols, z.e, true);
      framepart(b, dst, rows, z.d, false);
      auto pivot = select_cols(select_rows(A, rows), cols);
      if (cur.r)
        z.U = invert(Mat(pivot));
      if (verify)
        assert(mm(pivot, z.U).view().isId());
      z.save(t.s, p + 1);
    }
    if (detail)
      printf("stage %s p%d %d -> %d rank %d left %d times %.3f %.3f %.3f %.3f "
             "rss %ld\n",
             serial(t.s).c_str(), p, a.n, b.n, cur.r, h, r - q, s - r, w - s,
             now() - w, resident());
    fflush(stdout);
    prev = std::move(cur);
    a = std::move(b);
    old = std::move(A);
  }
  printf("e2 %s", serial(t.s).c_str());
  for (int z : e)
    printf(" %d", z);
  printf(" cpu %.3f total %.3f rss %ld basis %.1f tool %.1f sym %.3f\n",
         now() - start, now(), resident(), basisBytes / 1e6, toolBytes / 1e6,
         makeSeconds);
  clear_frames();
}
int main(int argc, char **argv) {
  assert(argc >= 6);
  input(argv[1]);
  family = atoi(argv[2]);
  threshold = atoi(argv[3]);
  directory = argv[4];
  filesystem::create_directories(directory);
  detail = verbose = getenv("DETAIL");
  verify = visual = getenv("VERIFY");
  setvbuf(stdout, nullptr, _IOLBF, 0);
  for (int i = 5; i < argc; i++)
    solvebase({part(argv[i]), 0});
}
