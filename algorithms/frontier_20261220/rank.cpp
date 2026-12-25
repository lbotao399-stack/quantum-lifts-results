#include "rank.hpp"
bool verbose = false;

static Vec complement(int n, const Vec &v) {
  Vec m(n, 1), u;
  for (int x : v) {
    assert(m[x]);
    m[x] = 0;
  }
  for (int i = 0; i < n; i++)
    if (m[i])
      u.push_back(i);
  return u;
}

static bool later(const Shape &a, const Shape &b) {
  return lexicographical_compare(b.rbegin(), b.rend(), a.rbegin(), a.rend());
}
static Vec permutation(int n, int seed) {
  Vec v = series(n);
  uint64_t x = unsigned(seed);
  for (int j = n - 1; j > 0; j--) {
    x = x * 6364136223846793005ULL + 1;
    int i = (x >> 32) % (j + 1);
    swap(v[j], v[i]);
  }
  return v;
}

Filter::Filter(Splits &op, int y, const Mask &old) {
  domain = op.paths.spaces(y);
  image = op.paths.spaces(y + 1);
  Mask fresh;
  map<Shape, set<Shape>> incidence;
  int in = 0;
  for (auto &[w, n] : domain) {
    auto it = old.find(w);
    if (it == old.end())
      fresh[w] = series(n);
    else {
      fresh[w] = complement(n, it->second);
      in += it->second.size();
    }
    for (auto &l : targets(w))
      if (image.count(l))
        incidence[w].insert(l);
  }
  Matrices active;
  vector<Shape> order;
  for (auto &[w, n] : image)
    order.push_back(w);
  sort(order.begin(), order.end(), later);
  for (const Shape &l : order) {
    int h = free.size();
    Mask add;
    set<Shape> targets{l};
    for (auto &[w, v] : fresh)
      if (incidence[w].count(l)) {
        auto &pos = add[w];
        pos.assign(domain.at(w), -1);
        for (int i : v) {
          pos[i] = free.size();
          free.emplace_back(w, i);
        }
        targets.insert(incidence[w].begin(), incidence[w].end());
      }
    for (auto &[w, _] : add)
      fresh.erase(w);
    int n = free.size();
    for (auto &a : targets) {
      auto &M = active[a];
      if (M.m && M.n == n)
        continue;
      Mat temp(image.at(a), n);
      if (M.m)
        temp.col(0, h).assign(M);
      M = std::move(temp);
      if (n != h)
        for (auto &[w, v] : add)
          if (incidence[w].count(a))
            op.insert(w, a, v, M);
    }
    Mat A = std::move(active.at(l));
    active.erase(l);
    double start = now();
    // Permuting the panel columns reduces late pivots. Restore the
    // external order on both the kernel and the free labels.
    Vec v = n >= 1200 ? permutation(n, 191 * n + 257 * A.m) : series(n);
    if (n >= 1200)
      A = select_cols(A, v);
    record.emplace_back();
    auto &stage = record.back();
    stage.factor = Factor(std::move(A));
    Mat K = stage.factor.kernel();
    if (n >= 1200) {
      stage.K = Mat(n, K.n);
      for (int i = 0; i < n; i++)
        copy_n(K[i], K.n, stage.K[v[i]]);
      K.clear();
    } else
      stage.K = std::move(K);
    Vec piv = stage.factor.cols;
    for (int &j : piv)
      j = v[j];
    for (int &j : stage.factor.free)
      j = v[j];
    for (auto &[a, M] : active) {
      Mat L(M.m, piv.size());
      for (int i = 0; i < M.m; i++)
        for (int j = 0; j < int(piv.size()); j++)
          if (piv[j] < M.n)
            L[i][j] = M[i][piv[j]];
      if (L.any())
        stage.below.emplace(a, std::move(L));
      M = mm(M, stage.K.row(0, M.n));
    }
    for (auto it = active.begin(); it != active.end();) {
      if (!it->second.any())
        it = active.erase(it);
      else
        ++it;
    }
    auto &step = record.back();
    auto &F = step.factor;
    rank += F.r;
    step.w = l;
    step.previous = h;
    step.labels = std::move(free);
    free.clear();
    for (int j : F.free)
      free.push_back(step.labels[j]);
    pivots[l].assign(F.rows.begin(), F.rows.begin() + F.r);
    if (verbose && max(F.A.m, F.A.n) > 500)
      printf("  panel %d %s %d %d %d %.3f s %ld\n", y, serial(l).c_str(), F.A.m,
             F.A.n, F.r, now() - start, resident());
  }
  for (auto &[w, S] : fresh)
    for (int j : S)
      free.emplace_back(w, j);
  assert(active.empty());
  assert(size_of(domain) == in + rank + int(free.size()));
}

Matrices Filter::right() const {
  int k = free.size();
  Matrices out = zeros(domain, k);
  for (int i = 0; i < k; i++)
    out.at(free[i].first)[free[i].second][i] = 1;
  Mat G = eye(k);
  for (auto it = record.rbegin(); it != record.rend(); it++) {
    auto &r = *it;
    Mat T = mm(r.K, G.row(0, r.K.n));
    for (int j = r.previous; j < int(r.labels.size()); j++) {
      auto &[w, i] = r.labels[j];
      copy_n(T[j], k, out.at(w)[i]);
    }
    G = Mat(T.row(0, r.previous));
  }
  return out;
}
Matrices Filter::left(const Labels &labels) const {
  int k = labels.size();
  Matrices out = zeros(image, k);
  for (int j = 0; j < k; j++)
    out.at(labels[j].first)[labels[j].second][j] = 1;
  for (auto it = record.rbegin(); it != record.rend(); it++) {
    const auto &F = it->factor;
    Mat rhs(F.r, k);
    for (const auto &[w, M] : it->below) {
      const auto &x = out.at(w);
      if (!x.any())
        continue;
      for (int j = 0; j < M.m; j += 1024) {
        int m = min(1024, M.m - j);
        addmul(rhs, tr(M.row(j, m)), x.row(j, m), -1);
      }
    }
    auto &x = out.at(it->w);
    auto seed = select_rows(x, Vec(F.rows.begin() + F.r, F.rows.end()));
    x = F.dual(seed, rhs);
  }
  return out;
}
void Filter::thin() {
  for (auto &s : record) {
    s.K.clear();
    s.labels.clear();
  }
}

Mat dense(Splits &op, const Dims &domain, const Dims &image) {
  Mat Q(size_of(image), size_of(domain));
  int x = 0;
  for (auto &[w, n] : domain) {
    int z = 0;
    auto v = targets(w);
    for (auto &[l, h] : image) {
      if (find(v.begin(), v.end(), l) != v.end())
        op.insert(w, l, series(n), Q.sub(z, x, h, n));
      z += h;
    }
    x += n;
  }
  return Q;
}
Mat gather(const Matrices &v) {
  int k = 0, m = 0;
  for (auto &[w, a] : v) {
    k = a.n;
    m += a.m;
  }
  Mat X(m, k);
  int x = 0;
  for (auto &[w, a] : v) {
    X.row(x, a.m).assign(a);
    x += a.m;
  }
  return X;
}
Matrices scatter(View a, const Dims &d) {
  int x = 0;
  Matrices out;
  for (auto &[w, h] : d) {
    out.emplace(w, Mat(a.row(x, h)));
    x += h;
  }
  assert(x == a.m);
  return out;
}
Mat evaluate(const Matrices &L, const Matrices &R) {
  Mat B(L.begin()->second.n, R.begin()->second.n);
  for (auto &[w, M] : L)
    addmul(B, tr(M), R.at(w));
  return B;
}
void closed(Splits &op, const Matrices &x, const Dims &target, bool transpose) {
  int k = x.begin()->second.n;
  Matrices r = zeros(target, k);
  const auto &D = transpose ? r : x;
  for (auto &[w, q] : D) {
    if (!transpose && !q.any())
      continue;
    for (const auto &l : targets(w)) {
      if (transpose) {
        if (x.count(l))
          op.apply(w, l, x.at(l), r.at(w), true);
      } else if (r.count(l))
        op.apply(w, l, q, r.at(l), false);
    }
  }
  for (auto &[w, v] : r)
    assert(!v.any());
}
