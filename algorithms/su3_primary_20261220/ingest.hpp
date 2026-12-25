#pragma once
#include <array>
#include <unordered_map>

namespace source {
using Pairing = pair<string, string>;
using Cut = vector<Shape>;
vector<Shape> tableaux(const Shape &s) {
  if (s.empty())
    return {""};
  vector<Shape> out;
  for (int j : corners(s))
    for (auto u : tableaux(drop(s, j))) {
      u += char(j);
      out.push_back(u);
    }
  return out;
}
vector<Cut> cuts(Shape s, const Shape &t, Shape k) {
  if (k.empty())
    return s == t ? vector<Cut>{{s}} : vector<Cut>{};
  vector<Cut> out;
  for (const auto &u : grow(s, t, k[0]))
    for (auto v : cuts(u, t, k.substr(1))) {
      v.insert(v.begin(), s);
      out.push_back(v);
    }
  return out;
}
Strip compress(const Cut &v) {
  Strip M;
  M[""] = {1, 1};
  for (int j = 1; j < int(v.size()); j++) {
    Strip N;
    for (auto &[u, c] : M)
      for (auto &[w, e] : strip(v[j - 1], v[j], true))
        N[u + w] = {centre(c.first * e.first), centre(c.second * e.second)};
    M.swap(N);
  }
  return M;
}
struct Young {
  struct Action {
    int i, j;
    Q f;
  };
  vector<vector<Action>> moves;
  map<Shape, int> label;
  Shape root;
  int n;
  vector<vector<pair<int, Q>>> rows;
  vector<pair<Shape, Cut>> index;
  map<Shape, Coeffs> known;
  Young(Paths &p, Shape signature) {
    auto t = p.t;
    moves.resize(degree(t) - 1);
    for (int i = 0; i < len(t); i++)
      root += Shape(t[i], i);
    for (auto &w : tableaux(t)) {
      int k = int(label.size());
      label[w] = k;
    }
    n = int(label.size());
    assert(n == (degree(t) == 15 ? 25025 : 42));
    for (const auto &[w, k] : label) {
      Shape h(len(t), 0);
      for (int q = 0; q + 1 < len(w); q++) {
        int i = w[q], j = w[q + 1];
        int d = h[j] - j - h[i] + i + (i == j);
        if (abs(d) == 1) {
          if (d == -1)
            moves[q].push_back({k, k, -1});
        } else {
          auto v = w;
          swap(v[q], v[q + 1]);
          int l = label.at(v);
          if (l > k)
            moves[q].push_back({k, l, inv(d)});
        }
        ++h[i];
      }
    }
    for (auto &s : p.parents(signature)) {
      for (auto &u : tableaux(s))
        for (auto &v : cuts(s, t, signature)) {
          index.emplace_back(u, v);
          rows.emplace_back();
          for (auto &[w, c] : compress(v))
            rows.back().push_back({label.at(u + w), c.second});
        }
    }
    printf("Taylor paths %zu %d\n", rows.size(), n);
    if (n == 25025)
      assert(rows.size() == 250);
  }
  const Coeffs &raw(Shape word) {
    auto [it, fresh] = known.try_emplace(word);
    auto &out = it->second;
    if (!fresh)
      return out;
    Coeffs x(n);
    Shape start = root;
    if (n == 42)
      swap(start[7], start[8]);
    x[label.at(start)] = 1;
    auto w = root;
    for (int i = 0; i < len(word); i++) {
      int j = i;
      while (j < len(w) && w[j] != word[i])
        j++;
      assert(j < len(w));
      while (j > i) {
        --j;
        swap(w[j + 1], w[j]);
        for (auto [k, l, f] : moves[j]) {
          if (k == l)
            x[k] = -x[k];
          else {
            Q a = x[k], b = x[l];
            if (!a && !b)
              continue;
            Q z = f * (a + b);
            x[k] = centre(b + z);
            x[l] = centre(a - z);
          }
        }
      }
    }
    assert(w == word);
    for (auto &row : rows) {
      Q z = 0;
      for (auto [i, c] : row)
        z += x[i] * c;
      out.push_back(centre(z));
    }
    return out;
  }
};
using Colour = map<Shape, Q>;
using Strings = map<Pair, Colour>;
Strings strings() {
  Strings out;
  ifstream input("strings");
  assert(input);
  int n, a, q;
  while (input >> n >> a) {
    Shape w;
    for (int i = 0; i < n; i++) {
      input >> q;
      w += char(q);
    }
    Q v;
    input >> v;
    out[{a, n}][w] = v;
  }
  return out;
}
int vertex(int x) { return x % 32; }
int edge(int x) { return x / 32; }
int code(int x, int h) {
  assert(x < 32 && 32 * h + x < 128);
  return x + 32 * h;
}
void move(Colour &x, int r) {
  Colour y;
  for (auto &[w, z] : x)
    if (z) {
      int a = r ? vertex(w[r - 1]) : 0;
      int c = vertex(w[r + 1]);
      auto &L = links[a][c];
      int k = L.find(vertex(w[r]), edge(w[r]), edge(w[r + 1]));
      for (int l = 0; l < L.T.m; l++)
        if (L.T[l][k]) {
          auto [b, i, j] = L.steps[l];
          auto u = w;
          u[r] = code(b, i);
          u[r + 1] = code(c, j);
          auto &h = y[u];
          h = centre(h + z * L.T[l][k]);
        }
    }
  x.swap(y);
}
Colour sorted(const Pairing &pattern, const Strings &coeff) {
  auto [w, traces] = pattern;
  Colour x{{"", 1}};
  for (char h : traces) {
    Colour tmp;
    for (auto &[u, z] : x)
      for (auto &[s, q] : coeff.at({u.empty() ? 0 : u.back(), h - '0'})) {
        auto &y = tmp[u + s];
        y = centre(y + z * q);
      }
    x.swap(tmp);
  }
  for (auto it = x.begin(); it != x.end();)
    if (it->first.back() != 1)
      it = x.erase(it);
    else
      ++it;
  for (int j = 1; j < int(w.size()); j++) {
    for (int i = j - 1; i >= 0 && w[i] > w[i + 1]; i--) {
      swap(w[i], w[i + 1]);
      move(x, i);
    }
  }
  assert(is_sorted(w.begin(), w.end()));
  return x;
}
Mat left_vec(Shape w, Shape u, Shape t) {
  if (w.empty()) {
    assert(t.empty());
    return eye(1);
  }
  int i = u.back(), b = vertex(w.back()), k = edge(w.back());
  w.pop_back();
  u.pop_back();
  int a = w.empty() ? 0 : vertex(w.back());
  auto s = drop(t, i);
  if (!dim(t, b) || !dim(s, a))
    return Mat(dim(t, b), 1);
  return mm(single(one(t, b, i), s, a, b, k), left_vec(w, u, s));
}
Mat right_vec(Paths &p, int a, Shape w, const Cut &v, int i) {
  if (w.empty()) {
    assert(a == p.goal && i + 1 == int(v.size()));
    return eye(1);
  }
  int b = vertex(w.front()), k = edge(w.front());
  Shape tail;
  for (int j = i + 1; j < int(v.size()); j++)
    tail += char(degree(v[j]) - degree(v[j - 1]));
  auto &r = p.rest(v[i], a, tail);
  Mat out(r.n, 1);
  auto it = r.ranges.find({v[i + 1], b, k});
  if (it == r.ranges.end())
    return out;
  auto [x, n] = it->second;
  auto u = right_vec(p, b, w.substr(1), v, i + 1);
  assert(u.m == n);
  if (r.D.n)
    return mm(r.D.col(x, n), u);
  out.row(x, n).assign(u);
  return out;
}
struct Block {
  int leftSize, rightSize;
  map<Shape, int> pre, post;
  map<Shape, Mat> A;
  map<Cut, Mat> B;
  void collect(int b, Shape w, int k, int target, bool initial) {
    if (!k) {
      if (b == target) {
        auto &s = initial ? pre : post;
        int n = int(s.size());
        s.emplace(w, n);
      }
      return;
    }
    for (auto [c, j] : nodes[b].step)
      if (nodes[c].dist <= (initial ? rightSize + k - 1 : k - 1))
        collect(c, w + char(code(c, j)), k - 1, target, initial);
  }
  Block(Paths &p, int b, const Shape &s, const Shape &w) {
    leftSize = degree(s);
    rightSize = len(w);
    collect(0, "", leftSize, b, true);
    collect(b, "", rightSize, 1, false);
    for (auto &u : tableaux(s)) {
      auto &L = A[u];
      L = Mat(dim(s, b), int(pre.size()));
      for (auto &[w, k] : pre)
        L.col(k, 1).assign(left_vec(w, u, s));
    }
    for (auto &v : cuts(s, p.t, w)) {
      auto &R = B[v];
      R = Mat(p.rest(s, b, w).n, int(post.size()));
      for (auto &[w, k] : post)
        R.col(k, 1).assign(right_vec(p, b, w, v, 0));
      R = tr(R);
    }
  }
};
void literal(Paths &p, Shape l, Mat &M, bool seed) {
  Young Y(p, l);
  map<Pairing, Coeffs> total;
  ifstream input(seed ? "seed" : "source");
  assert(input);
  Q z;
  int n = 0;
  Shape w, s, t;
  while (input >> z >> w >> s >> t) {
    if (seed) {
      Shape mask;
      for (auto i : s)
        if (i > '1')
          mask += char(i - '0');
      sort(mask.begin(), mask.end());
      if (mask != l)
        continue;
    }
    ++n;
    for (auto &i : w)
      i -= '0';
    const auto &h = Y.raw(w);
    auto &u = total[{s, t}];
    u.resize(h.size());
    for (int j = 0; j < int(h.size()); j++)
      u[j] = centre(u[j] + h[j] * z);
  }
  printf("input %d %zu %zu %.3f\n", n, Y.known.size(), total.size(), now());
  if (!seed)
    assert(n == 6139 && Y.known.size() == 635 && total.size() == 97);
  else
    assert(n == (l.size() == 3 ? 71588 : 16616));
  auto coeff = strings();
  int singles = degree(p.t) - degree(l);
  map<Key, Block> blocks;
  auto &layout = p.layout(l);
  for (auto &[key, pos] : layout.entry)
    blocks.try_emplace(key, p, key.second, key.first, l);
  printf("blocks %zu %d %.3f\n", blocks.size(), M.m, now());
  int paths = 0;
  for (auto &[pat, u] : total) {
    auto S = sorted(pat, coeff);
    paths += int(S.size());
    map<int, Colour> packets;
    for (auto &[v, c] : S)
      if (c)
        packets[vertex(v[singles - 1])][v] = c;
    for (auto &[key, m] : blocks) {
      int b = key.second;
      if (!packets.count(b))
        continue;
      Mat C(int(m.pre.size()), int(m.post.size()));
      for (auto &[v, c] : packets.at(b))
        C[m.pre.at(v.substr(0, singles))][m.post.at(v.substr(singles))] = c;
      auto [offset, count, h] = layout.entry.at(key);
      View out{M[offset], count, h, h};
      map<Shape, Mat> left;
      for (int j = 0; j < int(u.size()); j++)
        if (u[j]) {
          auto &[pre, tail] = Y.index[j];
          if (tail.front() != key.first)
            continue;
          auto [it, added] = left.try_emplace(pre);
          if (added)
            it->second = mm(m.A.at(pre), C);
          addmul(out, it->second, m.B.at(tail), u[j]);
        }
    }
  }
  printf(
      "literal %d paths, nonzero rows %td %.3f\n", paths,
      count_if(M.buf.begin(), M.buf.end(), [](const Q &i) { return i != 0; }),
      now());
  assert(M.any());
}
Mat load(Paths &p, const Dims &d) {
  auto x = zeros(d, 1);
  if (degree(p.t) == 15)
    literal(p, Shape(5, 2), x.at(Shape(5, 2)), false);
  else {
    assert(degree(p.t) == 10);
    for (const Shape &w : vector<Shape>{Shape(3, 2), Shape({2, 3})})
      literal(p, w, x.at(w), true);
  }
  return gather(x);
}
} // namespace source
