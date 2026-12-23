#pragma once

struct Repack {
  Paths &p, &q;
  map<TailKey, Mat> changes;
  const Mat &matrix(const Shape &s, int a, const Shape &w) {
    auto [it, add] = changes.try_emplace({s, a, w});
    Mat &M = it->second;
    if (!add)
      return M;
    const auto &X = p.rest(s, a, w);
    const auto &Y = q.rest(s, a, w);
    assert(X.n == Y.n && X.n > 0);
    if (w.empty() || w.front() == w.back()) {
      M = eye(X.n);
      return M;
    }
    const auto &E = p.pull(s, a, w, w.front());
    const auto &D = q.pull(s, a, w, w.front());
    M = Mat(Y.n, X.n);
    assert(E.size() == D.size());
    for (const auto &[key, f] : E) {
      const auto &[u, b, k] = key;
      addmul(M, D.at(key).D, mm(matrix(u, b, w.substr(1)), f.E));
    }
    return M;
  }
  Matrices convert(const Matrices &v) {
    Matrices r;
    for (const auto &[w, x] : v) {
      const auto &old = p.layout(w).entry;
      const auto &newer = q.layout(w).entry;
      Mat y(x.m, x.n);
      assert(old.size() == newer.size());
      for (const auto &[key, b] : old) {
        auto a = newer.at(key);
        assert(a.h == b.h && a.n == b.n);
        if (w.empty() || w.front() == w.back()) {
          y.row(a.x, a.size()).assign(x.row(b.x, b.size()));
          continue;
        }
        auto &B = matrix(key.first, key.second, w);
        assert(B.m == a.h && B.n == b.h);
        for (int i = 0; i < a.n; i++)
          addmul(y.row(a.x + i * a.h, a.h), B, x.row(b.x + i * b.h, b.h));
      }
      printf("repacked %s %d at %.3f, MiB %ld\n", serial(w).c_str(), y.m, now(),
             long(active_bytes >> 20));
      r.emplace(w, std::move(y));
      changes.clear();
      for (auto pt : {&p, &q})
        for (auto &[k, v] : pt->parts)
          v.tools.clear();
    }
    return r;
  }
};
