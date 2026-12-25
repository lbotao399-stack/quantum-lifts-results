#include "tail.hpp"
static void project(Mat &Q, Rest &r) {
  int n = Q.m;
  if (n <= 96)
    assert(mm(Q, Q).buf == Q.buf);
  int t = 0;
  for (int i = 0; i < n; i++)
    t += Q[i][i];
  Factor F{Mat(Q)};
  int k = r.n = F.r;
  assert(!mod(t - k));
  if (k == n || k == 0)
    return;
  r.E = select_cols(Q, F.cols);
  F.A.clear();
  Vec rows(F.rows.begin(), F.rows.begin() + k);
  r.D = mm(invert(select_rows(r.E, rows)), select_rows(Q, rows));
  assert(mm(r.D, r.E).view().isId());
}
const vector<Shape> &Paths::parents(const Shape &w) {
  auto [it, added] = possible.try_emplace(w);
  auto &ans = it->second;
  if (added) {
    if (w.empty())
      ans.push_back(t);
    else {
      int d = degree(t) - degree(w);
      set<Shape> choices;
      for (const auto &s : parents(w.substr(1))) {
        // Delete a vertical strip of w.front() from s.
        Shape u = s;
        auto collect = [&](auto &&self, int end, int k) -> void {
          if (!k) {
            assert(degree(u) == d);
            Shape a = u;
            while (!a.empty() && !a.back())
              a.pop_back();
            choices.insert(a);
            return;
          }
          for (int i = end - 1; i >= k - 1; i--) {
            if (u[i] <= width(u, i + 1))
              continue;
            --u[i];
            self(self, i, k - 1);
            ++u[i];
          }
        };
        collect(collect, len(s), w[0]);
      }
      ans.assign(choices.begin(), choices.end());
    }
  }
  return ans;
}
template <class Fun>
static void next(Paths &p, const Shape &s, int a, const Shape &w, Fun fn) {
  const auto &v = p.parents(w.substr(1));
  for (const auto &u : grow(s, p.t, w[0]))
    if (binary_search(v.begin(), v.end(), u)) {
      for (auto [b, h] : nodes[a].step)
        if (nodes[b].dist < len(w))
          fn(u, b, h);
    }
}
struct Mid {
  Shape u;
  int b, h, g;
};
static int swap_entry(const Shape &s, int a, const Shape &v, int c, int i,
                      int j, const Mid &x, const Mid &y) {
  const auto &L = links[a][c];
  int f = L.T[L.find(y.b, y.h, y.g)][L.find(x.b, x.h, x.g)];
  return f ? centre(f * exchange(s, x.u, v, y.u, i, j)) : 0;
}
Rest &Paths::rest(const Shape &s, int a, const Shape &w) {
  auto [it, created] = parts.try_emplace({s, a, w});
  auto &out = it->second;
  if (!created)
    return out;
  if (w.empty()) {
    out.n = (s == t && a == goal);
    return out;
  }
  if (nodes[a].dist > len(w))
    return out;
  auto &shapes = parents(w);
  if (!binary_search(shapes.begin(), shapes.end(), s))
    return out;
  int i = w.front(), mult = multiplicity(w, i), off = 0;
  auto rem = w.substr(1);
  next(*this, s, a, w, [&](const Shape &u, int b, int h) {
    int k = rest(u, b, rem).n;
    if (k) {
      out.ranges[{u, b, h}] = {off, k};
      off += k;
    }
  });
  if (!off || mult == 1) {
    out.n = off;
    return out;
  }
  // Coordinates with the first letter free and the remaining letters
  // already projected. Compress the swap of the first two positions.
  Mat M = eye(off);
  struct Piece {
    Mid x;
    Range first, second;
    Rest *sub;
  };
  map<Key, vector<Piece>> list;
  for (auto &[f, r] : out.ranges) {
    auto &[u, b, h] = f;
    auto &p = rest(u, b, rem);
    for (auto &[q, o] : p.ranges) {
      auto &[v, c, g] = q;
      list[{v, c}].push_back({{u, b, h, g}, r, o, &p});
    }
  }
  int factor = sign(i + 1) * (mult - 1);
  for (auto &[v, rows] : list) {
    for (auto &x : rows)
      for (auto &y : rows) {
        int f = swap_entry(s, a, v.first, v.second, i, i, x.x, y.x) * factor;
        if (!f)
          continue;
        int n = x.second.n;
        assert(n == y.second.n);
        auto l = y.first, k = x.first;
        View V = M.sub(l.x, k.x, l.n, k.n);
        const auto &E = x.sub->E;
        const auto &D = y.sub->D;
        if (!E.n && !D.n) {
          for (int j = 0; j < n; j++) {
            auto &z = V[y.second.x + j][x.second.x + j];
            z = centre(z + f);
          }
        } else if (!E.n)
          V.col(x.second.x, n).plus(D.col(y.second.x, n), f);
        else if (!D.n)
          V.row(y.second.x, n).plus(E.row(x.second.x, n), f);
        else
          addmul(V, D.col(y.second.x, n), E.row(x.second.x, n), f);
      }
  }
  int r = inv(mult);
  for (auto &x : M.buf)
    x = centre(x * r);
  project(M, out);
  return out;
}

const Tools &Paths::pull(const Shape &s, int a, const Shape &w, int j) {
  Rest &m = rest(s, a, w);
  auto [it, added] = m.tools.try_emplace(j);
  auto &out = it->second;
  if (!added || !m.n)
    return out;
  assert(!w.empty());
  int i = w.front();
  if (i == j) {
    for (auto &[q, r] : m.ranges) {
      auto &f = out[q];
      if (m.E.m) {
        f.E = Mat(m.E.row(r.x, r.n));
        f.D = Mat(m.D.col(r.x, r.n));
      } else {
        f.E = Mat(r.n, m.n);
        f.D = Mat(m.n, r.n);
        for (int h = 0; h < r.n; h++)
          f.E[h][r.x + h] = f.D[r.x + h][h] = 1;
      }
    }
    return out;
  }
  Shape rem = remove_one(w, j);
  struct Entry {
    Mid x;
    Mat E, D;
  };
  map<Key, vector<Entry>> list;
  for (auto &[q, f] : pull(s, a, w, i)) {
    auto &[u, b, h] = q;
    for (auto &[d, g] : pull(u, b, w.substr(1), j)) {
      auto &[v, c, k] = d;
      list[{v, c}].push_back({{u, b, h, k}, mm(g.E, f.E), mm(f.D, g.D)});
    }
  }
  next(*this, s, a, Shape(1, char(j)) + rem, [&](const Shape &u, int b, int h) {
    int n = rest(u, b, rem).n;
    if (!n)
      return;
    auto &z = out[{u, b, h}];
    z.E = Mat(n, m.n);
    z.D = Mat(m.n, n);
    for (auto &[d, g] : pull(u, b, rem, i)) {
      auto &[v, c, k] = d;
      auto pos = list.find({v, c});
      if (pos == list.end())
        continue;
      Mid y = {u, b, h, k};
      for (auto &q : pos->second) {
        int f = swap_entry(s, a, v, c, i, j, q.x, y);
        int r = swap_entry(s, a, v, c, j, i, y, q.x);
        if (f)
          addmul(z.E, g.D, q.E, f);
        if (r)
          addmul(z.D, q.D, g.E, r);
      }
    }
  });
  if (m.n <= 96) {
    Mat z(m.n, m.n);
    for (auto &[q, f] : out)
      addmul(z, f.D, f.E);
    assert(z.view().isId());
  }
  return out;
}

const Layout &Paths::layout(const Shape &w) {
  auto [it, added] = layouts.try_emplace(w);
  Layout &out = it->second;
  if (added)
    for (const auto &s : parents(w)) {
      for (int a = 0; a < int(nodes.size()); a++) {
        if (nodes[a].dist > len(w))
          continue;
        int n = dim(s, a);
        if (!n)
          continue;
        int h = rest(s, a, w).n;
        if (!h)
          continue;
        out.entry[{s, a}] = {out.size, n, h};
        out.size += n * h;
      }
    }
  return out;
}
Dims Paths::spaces(int y) {
  Dims out;
  if (y > degree(t))
    return out;
  Shape w;
  auto gen = [&](auto &&self, int start, int need) -> void {
    if (!need) {
      int n = layout(w).size;
      if (n)
        out[w] = n;
      return;
    }
    if (len(w) >= y)
      return;
    for (int k = start; k <= len(t) && k - 1 <= need; k++) {
      w += char(k);
      self(self, k, need - k + 1);
      w.pop_back();
    }
  };
  gen(gen, 2, degree(t) - y);
  auto [x, z] = info.at(t).counts.at(y);
  int target = fold ? (goal ? z : x) : x + z;
  if (size_of(out) != target) {
    fprintf(stderr, "dimension mismatch %s %d %d got %d need %d\n",
            serial(t).c_str(), y, goal, size_of(out), target);
    assert(false);
  }
  return out;
}
