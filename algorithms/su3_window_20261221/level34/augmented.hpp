#pragma once
// The new columns have all packets in their support. Carry their
// coefficients through each cut alongside the active source packets.
static int augmented(Splits &op, int y, Mask &old, const Matrices &extra) {
  auto &p = op.paths;
  auto lo = p.spaces(y), hi = p.spaces(y + 1);
  map<Shape, set<Shape>> links;
  Mask pending;
  Matrices X;
  int incoming = 0, rank = 0;
  const int n = extra.begin()->second.n;
  int k = n;
  Mat R = eye(n);
  for (auto &[w, m] : lo) {
    incoming += old[w].size();
    pending[w] = complement(m, old[w]);
    for (auto &l : targets(w))
      if (hi.count(l))
        links[w].insert(l);
  }
  vector<Shape> order;
  for (auto &[l, m] : hi)
    order.push_back(l);
  sort(order.begin(), order.end(), later);
  for (auto &l : order) {
    const int m = hi[l];
    int h = k;
    Shape w = add_one(l, 2);
    Vec chosen;
    if (pending.count(w)) {
      assert(links[w].count(l));
      chosen = std::move(pending.at(w));
      pending.erase(w);
    }
    Mask fresh;
    for (auto &[a, v] : pending)
      if (links[a].count(l)) {
        fresh.emplace(a, std::move(v));
        h += fresh[a].size();
      }
    Mat B(m, h);
    if (k) {
      Mat Y = mm(extra.at(l), R);
      for (auto &[a, J] : X)
        if (links[a].count(l))
          op.apply(a, l, J, Y, false);
      B.col(0, k).assign(Y);
    }
    int offset = k;
    for (auto &[a, v] : fresh) {
      pending.erase(a);
      Vec col(lo[a], -1);
      for (int j : v)
        col[j] = offset++;
      op.insert(a, l, col, B);
    }
    assert(offset == h);
    Cut cut(op, w, l, chosen, std::move(B), l != order.back());
    rank += cut.piv.size();
    if (l == order.back()) {
      k = cut.free;
      break;
    }
    for (auto &[a, Z] : links)
      Z.erase(l);
    auto advance = [&](Mat &M) {
      Mat next(M.m, cut.free);
      if (k && cut.K.n)
        addmul(next.col(0, cut.K.n), M, cut.K.row(0, k));
      M = std::move(next);
    };
    advance(R);
    for (auto it = X.begin(); it != X.end();) {
      if (links[it->first].empty())
        it = X.erase(it);
      else {
        advance(it->second);
        ++it;
      }
    }
    offset = k;
    for (auto &[a, v] : fresh) {
      int r = v.size();
      if (!links[a].empty()) {
        X[a] = Mat(lo[a], cut.free);
        addcolumn(X[a], cut.K.row(offset, r), v, 0);
      }
      offset += r;
    }
    if (!chosen.empty() && !links[w].empty()) {
      X[w] = Mat(lo.at(w), cut.free);
      addcolumn(X[w], cut.V, chosen, 0);
    }
    k = cut.free;
    for (auto it = p.parts.begin(); it != p.parts.end();) {
      auto &a = get<2>(it->first);
      if (links.count(a) && links[a].empty())
        it = p.parts.erase(it);
      else {
        if (a == l)
          it->second.tools.clear();
        ++it;
      }
    }
  }
  for (auto &[w, z] : pending)
    k += z.size();
  assert(rank + incoming + k == size_of(lo) + n);
  return rank;
}
