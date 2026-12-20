#include "paths.hpp"

const Index &index1(const Shape &s, int b) {
  static map<Key, Index> idx;
  auto [it, created] = idx.try_emplace({s, b});
  Index &v = it->second;
  if (created) {
    for (auto [a, h] : nodes[b].incoming) {
      int n = dim(s, a);
      if (n) {
        v.choices.push_back({a, h, v.size, n});
        v.size += n;
      }
    }
    if (P == 239) {
      reverse(v.choices.begin(), v.choices.end());
      for (auto &row : v.choices)
        row.x = v.size - row.x - row.n;
    }
  }
  return v;
}

static Mat pair_matrix(const Shape &s, const Shape &u, const Shape &p, int b,
                       int i, int j) {
  const auto &L = index1(s, b);
  const auto &R = index1(u, b);
  Mat C(R.size, L.size);
  for (auto [a, h, x, m] : L.choices) {
    auto A = one(s, a, j);
    for (auto [c, g, r, n] : index1(p, a).choices) {
      const auto &t = links[c][b];
      int z = t.find(a, g, h);
      for (int row = 0; row < t.T.m; row++) {
        int f = t.T[row][z];
        if (!f)
          continue;
        auto [q, l, k] = t.steps[row];
        int y = R.find(q, k);
        if (y < 0)
          continue;
        auto B = one(u, q, i);
        int w = index1(p, q).find(c, l);
        assert(w >= 0);
        addmul(C.sub(y, x, dim(u, q), m), B->D.col(w, n), A->E.row(r, n), f);
      }
    }
  }
  return C;
}

using Label = tuple<Shape, int, int>;
using Queue = list<Label>;
struct Entry {
  Handle item;
  Queue::iterator pos;
};
static map<Label, Entry> frames;
static Queue pending;
static size_t bytes = 0;
size_t frame_cap = 48ull << 20;
void trim_frames(size_t budget) {
  while (bytes > budget && !pending.empty()) {
    auto &e = frames.at(pending.back());
    bytes -= e.item->E.size() + e.item->D.size();
    e.item.reset();
    pending.pop_back();
  }
}
static string filename(const Label &z) {
  auto &[t, b, j] = z;
  return "p" + serial(t) + "-" + to_string(b) + "-" + to_string(j);
}
static void keep(const Label &z, Handle f) {
  size_t n = f->E.size() + f->D.size();
  trim_frames(n >= frame_cap ? 0 : frame_cap - n);
  bytes += n;
  pending.push_front(z);
  frames[z] = {f, pending.begin()};
}
static void save_frame(const Shape &t, int b, int j, Handle f) {
  Label z(t, b, j);
  assert(!frames.count(z));
  FILE *file = fopen(filename(z).c_str(), "wb");
  assert(file);
  for (auto m : {&f->E, &f->D})
    assert(fwrite(m->buf.data(), 1, m->size(), file) == m->size());
  assert(fclose(file) == 0);
  keep(z, f);
}
static void prepare(const Shape &t, int b) {
  int d = dim(t, b);
  assert(d);
  auto choices = corners(t);
  int i = -1, n = -1;
  for (int j : choices) {
    int h = index1(drop(t, j), b).size;
    assert(h >= d);
    if (i < 0 || h <= n) {
      n = h;
      i = j;
    }
  }
  // Construct all parents before the large local exchanges.
  for (int j : choices) {
    auto s = drop(t, j);
    if (s.empty())
      continue;
    for (auto row : index1(s, b).choices)
      if (!frames.count({s, row.a, corners(s).front()}))
        prepare(s, row.a);
  }
  Shape s = drop(t, i);
  auto f = make_shared<Frames>();
  if (d == n) {
    f->E = eye(n);
    f->D = eye(n);
  } else {
    int j = -1;
    int best = 0;
    for (int q : corners(s)) {
      int value = 0;
      for (auto a : index1(s, b).choices)
        value += index1(drop(s, q), a.a).size;
      if (j < 0 || value < best) {
        j = q;
        best = value;
      }
    }
    assert(j >= 0);
    Mat X = pair_matrix(s, s, drop(s, j), b, j, j);
    int x = inv(content(t, i) - content(s, j));
    for (int k = 0; k < n; k++)
      X[k][k] = centre(X[k][k] - x);
    Factor L(std::move(X));
    assert(n - L.r == d);
    f->E = L.kernel();
    auto R = tr(L.dual(eye(d), Mat(L.r, d)));
    L = Factor();
    f->D = mm(invert(mm(R, f->E)), R);
    assert(mm(f->D, f->E).view().isId());
  }
  save_frame(t, b, i, f);
  for (int j : choices)
    if (i != j) {
      int x = inv(content(t, i) - content(t, j));
      Shape u = drop(t, j), p = drop(s, j);
      assert(p == drop(u, i));
      auto g = make_shared<Frames>();
      g->E = scale(mm(pair_matrix(s, u, p, b, i, j), f->E), inv(1 + x));
      g->D = scale(mm(f->D, pair_matrix(u, s, p, b, j, i)), inv(1 - x));
      assert(mm(g->D, g->E).view().isId());
      save_frame(t, b, j, g);
    }
}
Handle one(const Shape &t, int b, int i) {
  Label z(t, b, i);
  if (!frames.count(z))
    prepare(t, b);
  auto &e = frames.at(z);
  if (e.item) {
    pending.splice(pending.begin(), pending, e.pos);
    return e.item;
  }
  int n = index1(drop(t, i), b).size, m = dim(t, b);
  Handle v = make_shared<Frames>();
  v->E = Mat(n, m);
  v->D = Mat(m, n);
  FILE *file = fopen(filename(z).c_str(), "rb");
  assert(file);
  for (auto q : {&v->E, &v->D})
    assert(fread(q->buf.data(), 1, q->size(), file) == q->size());
  assert(fgetc(file) == EOF);
  assert(fclose(file) == 0);
  keep(z, v);
  return v;
}
Mat single2(const Shape &s, int a, const Shape &v, int c, int k) {
  const auto &lab = links[a][c];
  Mat out(dim(v, c), dim(s, a));
  for (const auto &[u, coef] : split(s, v, 1, 1)) {
    int i = which(s, u), j = which(u, v);
    auto H = one(v, c, j);
    for (int z = 0; z < lab.B.m; z++) {
      auto [b, h, g] = lab.steps[z];
      int f = lab.B[z][k] * coef.first;
      if (!f || !dim(u, b))
        continue;
      addmul(out, single(H, u, b, c, g), single(one(u, b, i), s, a, b, h), f);
    }
  }
  return out;
}
