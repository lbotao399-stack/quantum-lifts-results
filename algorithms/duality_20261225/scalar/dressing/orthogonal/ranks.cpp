#include "group.hpp"
#include <random>
#include "delete.hpp"
Mat drop_cols;
Mat hooks(Grid &b) {
  auto t = b.t.s;
  vector<string> names = {"ECC", "GCC", "FCCA", "ICC", "HCCA"};
  Mat X(b.n, 0);
  for (auto &tag : names) {
    auto s = part(tag);
    int k = degree(t) - degree(s) - 1;
    if (k < 2 || !inside(s, t) || !hook(s, t, 1).n())
      continue;
    auto &a = readplane(s, 0);
    assert(a.h() == 1 && hook(s, t, 1).n() == 1);
    auto x = unpack(a.w, a.R);
    auto r = Loop(s, k, 1, 0, x).get(t);
    assert(r.size() == 1);
    auto &z = r[0];
    Mat col(b.n, 1);
    Poly left = z;
    for (auto &[q, w] : b.data) {
      Poly y;
      for (auto &[l, c] : w)
        if (z.count(l)) {
          y[l] = z.at(l);
          left.erase(l);
        }
      if (y.empty())
        continue;
      auto C = pack(w, y, 1);
      for (auto &[id, v] : b.v[q])
        if (v.n)
          col.row(v.off, v.n).assign(mm(v.D, select_rows(C, v.idx)));
    }
    assert(left.empty());
    cout << "hook " << tag << " " << k << " " << col.any() << " " << now()
         << endl;
    X = hcat(X, col);
  }
  return X;
}

void store(const Grid &a, View R, View L) {
  Plane X;
  X.w = flatten(a.data);
  int n = dim(X.w);
  X.R = Mat(n, R.n);
  X.L = Mat(R.n, n);
  assert(R.m == a.n && L.m == R.n && L.n == R.m);
  if (R.n)
    for (auto &[q, w] : a.data) {
      Vec serials(dim(w));
      for (auto &[s, l] : w) {
        int lo = X.w.at(s).x;
        for (int i = 0; i < l.n; i++)
          serials[l.x + i] = lo + i;
      }
      for (auto &[i, v] : a.v.at(q)) {
        if (!v.n)
          continue;
        Vec z;
        for (auto k : v.idx)
          z.push_back(serials[k]);
        auto r = R.row(v.off, v.n), l = L.col(v.off, v.n);
        if (!a.p) {
          placeRows(X.R, z, r);
          placeCols(X.L, z, l);
        } else {
          placeRows(X.R, z, mm(v.E, r));
          placeCols(X.L, z, mm(l, v.D));
        }
      }
    }
  assert(mm(X.L, X.R).view().isId());
  X.save(a.t.s, a.p);
}
Mat diff(Grid &a, Grid &b, const Vec &take) {
  // Fold after projecting onto the target shift quotient. Apply this
  // identical row operation to the transgressions, including omitted rows.
  int count = int(take.size());
  int h = a.p == 1 && a.t.s == part("JCCB") ? min(b.n, count + 64) : b.n;
  Mat H(h, count);
  vector<vector<pair<int, int>>> maprow(b.n);
  mt19937 gen(358279);
  for (int i = 0; i < b.n; i++) {
    if (i < h)
      maprow[i].push_back({i, 1});
    else
      for (int j = 0; j < 3; j++)
        maprow[i].push_back({int(gen() % h), int(1 + gen() % (P - 1))});
  }

  if (a.p == 1 && a.t.s == part("JCCB")) {
    auto H0 = hooks(b);
    drop_cols = Mat(H.m, H0.n);
    for (int k = 0; k < H0.m; k++)
      for (auto [i, c] : maprow[k])
        for (int j = 0; j < drop_cols.n; j++)
          drop_cols[i][j] = centre(drop_cols[i][j] + c * H0[k][j]);
  }
  Vec mapto(a.n, -1);
  for (int i = 0; i < H.n; i++)
    mapto[take[i]] = i;
  size_t all = 0, used = 0;
  for (auto &[q, w] : a.data) {
    set<Signature> s;
    map<int, pair<Vec, Vec>> picked;
    for (auto &[z, v] : a.v[q]) {
      for (int i = 0; i < v.n; i++)
        if (mapto[v.off + i] >= 0) {
          auto &p = picked[z];
          p.first.push_back(i);
          p.second.push_back(mapto[v.off + i]);
        }
    }
    if (!picked.size())
      continue;
    for (auto &[v, o] : w)
      transitions(v, 0,
                  [&](const Rule &r, const Shape &h) { s.insert(packet(h)); });
    for (auto &t : s) {
      if (!b.data.count(t))
        continue;
      double start = now();
      Cut X(a.t, w, b.data.at(t), 0);
      auto mid = now();
      for (auto &[k, A] : X.out) {
        auto &[i, j] = k;
        auto &v = b.v[t].at(i);
        if (!v.n || !picked.count(j))
          continue;
        auto &u = a.v[q].at(j);
        auto &[cols, idx] = picked.at(j);
        Mat M = a.p ? mm(A, select_cols(u.E, cols)) : select_cols(A, cols);
        auto B = mm(v.D, M);
        if (!B.any())
          continue;
        for (int k = 0; k < B.m; k++)
          for (auto [i, c] : maprow[v.off + k]) {
            auto z = H[i];
            for (int j = 0; j < B.n; j++)
              z[idx[j]] = centre(z[idx[j]] + c * B[k][j]);
          }
      }
      all += X.attempted;
      used += X.used;
      if (getenv("DETAIL") && (now() - start > 0.25))
        cout << " cut " << serial(q.first) << "/" << serial(q.second) << "->"
             << serial(t.first) << "/" << serial(t.second) << " n "
             << X.out.size() << " raw " << X.attempted / 1000000 << " mem "
             << X.used / 1000000 << " seconds " << mid - start << " "
             << now() - mid << " " << resident() << endl;
    }
  }
  cout << "map " << a.p << " " << H.m << " " << H.n << " active "
       << active_bytes / 1000000 << " blocks " << used / 1000000 << " all "
       << all / 1000000 << " " << now() << endl;
  return H;
}
void run(const State &t) {
  auto init = now();
  drop_cols.clear();
  Grid a(t, 0);
  Factor prev(Mat(a.n, 0));
  Vec z;
  bool second = t.s == part("JCCB") || t.s == part("IBBBB") ||
                t.s == part("FCCB") || t.s == part("HCCB");
  for (int i = 0; i <= int(second); i++) {
    Grid b(t, i + 1);
    Vec take(prev.rows.begin() + prev.r, prev.rows.end());
    auto M = diff(a, b, take);
    Factor cur(std::move(M));
    clear_frames();
    int h = int(take.size()) - cur.r;
    // A nullspace of a folded matrix need not lift. Never store one.
    Mat R(a.n, h);
    placeRows(R, take, cur.kernel());
    Mat seed(take.size(), h);
    for (int j = 0; j < h; j++)
      seed[cur.free[j]][j] = 1;
    Mat L = tr(prev.dual(seed, Mat(prev.r, h)));
    assert(mm(L, R).view().isId());
    if (!i || t.s == part("IBBBB"))
      store(a, R, L);
    if (i == 1 && drop_cols.n) {
      int hh = cur.A.m - cur.r;
      Mat T = mm(tr(cur.dual(eye(hh), Mat(cur.r, hh))), drop_cols);
      Factor F{Mat(T)};
      cout << "cross " << serial(t.s) << " " << T.m << " " << T.n << " " << F.r
           << " " << now() << endl;
      assert(T.m == 66 && T.n == 5 && F.r == 2);
      F.rows.resize(F.r);
      auto B = select_rows(T, F.rows);
      for (int j = 0; j < B.m; j++) {
        for (int l = 0; l < B.n; l++)
          cout << int(B[j][l]) << " ";
        cout << endl;
      }
    }
    prev.A.clear();
    z.push_back(a.n);
    z.push_back(cur.r);
    z.push_back(h);
    cout << "stage " << serial(t.s) << " " << i << " " << a.n << " " << cur.r
         << " " << h << " " << now() << " " << resident() << " "
         << active_bytes / 1000000 << endl;
    prev = std::move(cur);
    a = std::move(b);
  }
  if (t.s == part("JCCB"))
    assert(z == Vec({6277, 6266, 11, 37329, 31061, 2}));
  if (t.s == part("IBBBB"))
    assert(z == Vec({238, 238, 0, 1915, 1661, 16}));
  cout << "e2 " << serial(t.s);
  for (int k : z)
    cout << " " << k;
  cout << " cpu " << now() - init << " total " << now() << " rss " << resident()
       << endl;
  clear_frames();
}
int main(int argc, char **argv) {
  input(argv[1]);
  directory = argv[2];
  readloop();
  filesystem::create_directories(directory);

  for (int i = 3; i < argc; i++)
    run({part(argv[i]), 0});
}
