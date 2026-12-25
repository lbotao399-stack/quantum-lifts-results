#include "group.hpp"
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
  Mat H(b.n, int(take.size()));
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
        placeCols(H.row(v.off, v.n), idx, B);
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
  Grid a(t, 0);
  Factor prev(Mat(a.n, 0));
  Vec z;
  for (int i = 0; i <= degree(t.s) - 10; i++) {
    Grid b(t, i + 1);
    Vec take(prev.rows.begin() + prev.r, prev.rows.end());
    auto M = diff(a, b, take);
    Factor cur(std::move(M));
    int h = int(take.size()) - cur.r;
    Mat R(a.n, h);
    placeRows(R, take, cur.kernel());
    Mat seed(take.size(), h);
    for (int j = 0; j < h; j++)
      seed[cur.free[j]][j] = 1;
    Mat L = tr(prev.dual(seed, Mat(prev.r, h)));
    assert(mm(L, R).view().isId());
    prev.A.clear();
    store(a, R, L);
    z.push_back(a.n);
    z.push_back(cur.r);
    z.push_back(h);
    cout << "stage " << serial(t.s) << " " << i << " " << a.n << " " << cur.r
         << " " << h << " " << now() << " " << resident() << " "
         << active_bytes / 1000000 << endl;
    prev = std::move(cur);
    a = std::move(b);
  }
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
  filesystem::create_directories(directory);

  for (int i = 3; i < argc; i++)
    run({part(argv[i]), 0});
}
