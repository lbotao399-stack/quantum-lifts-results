#include "variation.cpp"
Shape finish(Shape s, const Shape &path) {
  for (int j : path) {
    assert(j <= len(s));
    if (j == len(s))
      s += char(0);
    s[j]++;
    assert(!j || s[j - 1] >= s[j]);
  }
  return s;
}
int recouple(const Step &p, const Step &q, const Shape &mid, bool change) {
  static map<tuple<Step, Step, Shape, bool>, int> memo;
  auto [pos, added] = memo.try_emplace({p, q, mid, change});
  int &ret = pos->second;
  if (!added)
    return ret;
  auto s = p.front();
  int n = degree(p.back()) - degree(s);
  Vec order;
  for (int i = 1; i < n; ++i)
    order.push_back(i);
  order.push_back(0);
  Line tmp, rem;
  for (auto &[a, b] : join(p, false))
    tmp[a] = b.first;
  for (auto &[a, b] : reorder(s, tmp, order)) {
    if (!b)
      continue;
    Shape t = a.substr(0, n - 1);
    if (finish(s, t) != mid)
      continue;
    for (auto &[h, k] : strip(mid, q.back(), false))
      rem[t + h] = centre(b * k.first);
  }
  if (rem.empty())
    return 0;
  order = {n - 1, n, n + 1};
  for (int i = 0; i < n - 1; i++)
    order.push_back(i);
  if (change)
    swap(order[2], order[3]);
  return ret = coeff(reorder(s, rem, order), join(q, false), false);
}
void moment(Paths &L, Paths &R, const Shape &mid, const Matrices &src,
            Matrices &dst) {
  Shape two(2, 2), three(1, 3);
  for (auto &[w, X] : src)
    for (auto &[key, srcpos] : L.layout(w).entry) {
      auto &[u, b] = key;
      View data = X.row(srcpos.x, srcpos.size());
      if (!data.any())
        continue;
      for (auto &[head, H] : L.pull(u, b, w, w.front())) {
        auto &[z, f, h] = head;
        assert(H.E.m == 1);
        auto send = [&](Shape s, int a, View E, int k, int fac) {
          if (!inside(s, mid))
            return;
          int end = k == 0 ? b : f;
          Step p{s};
          if (k == 0)
            p.push_back(u);
          if (w == two)
            p.push_back(z);
          p.push_back(L.t);
          const Shape &tail = k == 2 ? two : w;
          if (!dst.count(tail))
            return;
          for (auto &[out, pos] : R.layout(tail).entry) {
            auto &[r, c] = out;
            if (!inside(s, r))
              continue;
            if (!k && c != b)
              continue;
            for (auto &[o, G] : R.pull(r, c, tail, tail.front())) {
              auto &[l, d, g] = o;
              if (k != 2 && d != f)
                continue;
              assert(G.D.n == 1);
              for (auto [i, j, y] : triples.at({a, end})) {
                if (k == 1 && j != c)
                  continue;
                if (k == 2 && (i != c || j != d))
                  continue;
                auto combine = [&](Step q, Mat D) {
                  if (tail == two)
                    q.push_back(l);
                  q.push_back(R.t);
                  int v = recouple(p, q, mid, k == 2);
                  if (!v)
                    return;
                  if (E.n)
                    D = mm(D, E);
                  tensor_add(dst.at(tail).row(pos.x, pos.size()), data,
                             centre(centre(v * y) * fac), D, mm(G.D, H.E));
                };
                for (auto &x : grow(s, r, 1)) {
                  if (!dim(x, i))
                    continue;
                  Mat A(single(one(x, i, which(s, x)), s, a, i, 0));
                  if (k == 2) {
                    assert(x == r);
                    combine({s, r}, std::move(A));
                    continue;
                  }
                  for (auto &v : grow(x, r, 1)) {
                    if (!dim(v, j))
                      continue;
                    Mat B = mm(single(one(v, j, which(x, v)), x, i, j, 0), A);
                    if (k == 1) {
                      assert(v == r);
                      combine({s, x, r}, std::move(B));
                      continue;
                    }
                    combine({s, x, v, r},
                            mm(single(one(r, c, which(v, r)), v, j, c, 0), B));
                  }
                }
              }
            }
          }
        };
        for (int i : corners(u)) {
          auto s = drop(u, i);
          int m = centre(centre(ntab(s) * inv(ntab(u))) * degree(u));
          auto e = one(u, b, i);
          for (auto [a, h, x, n] : index1(s, b).choices)
            send(s, a, e->E.row(x, n), 0, m);
        }
        send(u, b, View{}, 1, w == two ? 12 : 9);
        if (w == three)
          send(u, b, View{}, 2, -18);
      }
    }
}
