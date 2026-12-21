#include "project.hpp"
using Open = map<Key, Mat>;
using Stage = map<Shape, Open>;
using Final = map<string, Mat>;
Final results;
int N;

void join_in(Open &dest, int i, const Shape &path, View src, int c) {
  if (!c)
    return;
  auto [it, created] = dest.try_emplace(Key{path, i}, src.m, src.n);
  it->second.view().plus(src, c);
}

const Line &retain(const Shape &s, const Shape &t, const Shape &trail,
                   bool close) {
  static map<tuple<Shape, Shape, Shape, bool>, Line> memo;
  auto [it, created] = memo.try_emplace({s, t, trail, close});
  Line &out = it->second;
  if (!created)
    return out;
  auto v = expand(joined({s, t}, sp));
  if (trail.empty()) {
    assert(!close);
    return out = std::move(v);
  }
  int h = len(trail);
  assert(h == 2 || h == 4 || h == 6);
  Line u;
  for (auto &[q, f] : v)
    u[q + trail] = f;
  // The active endpoints are the first and last pair. Keep the other
  // open pairs on the left. The inner edge goes to the right.
  Vec turn = h == 2   ? Vec{0, 3, 1, 2}
             : h == 4 ? Vec{2, 3, 0, 5, 1, 4}
                      : Vec{2, 3, 4, 5, 0, 7, 1, 6};
  auto z = reorder(s, u, turn);
  auto e = finish(t, trail);
  assert(group(e));
  for (auto &[w, x] : z)
    if (x) {
      auto a = w.substr(0, h);
      auto d = finish(s, a);
      if (!group(d))
        continue;
      assert(edge(d, e) == w.substr(h));
      int k = centre(x * canonical(e).dual.at(d));
      if (close) {
        auto b = a.substr(0, h - 2);
        auto c = finish(s, b);
        if (!group(c))
          continue;
        assert(edge(c, d) == a.substr(h - 2));
        k = centre(k * canonical(d).dual.at(c));
        a = b;
        if (sp)
          k = -k;
      }
      out[a] = centre(out[a] + k);
    }
  erase_if(out, [](auto &a) { return a.second == 0; });
  return out;
}
void branch(const Shape &start, const Shape &t, const Open &a, Stage *advance,
            Stage *close) {
  for (int i : corners(t)) {
    Shape u = drop(t, i);
    if (!horizontal(u, start))
      continue;
    for (auto &[pair, Z] : a) {
      auto &[trail, b] = pair;
      if (!Z.any())
        continue;
      auto f = one(t, b, i);
      for (auto [c, h, x, n] : index1(u, b).choices) {
        Mat W;
        for (int q = 0; q < 2; q++) {
          Stage *dest = q ? close : advance;
          if (!dest)
            continue;
          auto &maps = retain(verts[c], verts[b], trail, q);
          if (maps.empty())
            continue;
          if (!W.n)
            W = mm(f->E.row(x, n), Z);
          if (!W.any())
            break;
          for (auto &[path, y] : maps)
            join_in((*dest)[u], c, path, W, y);
        }
      }
    }
  }
}
void circles(const Shape &s, const Open &a, int special, int high,
             const string &prefix) {
  if (s.empty()) {
    assert(!special);
    for (auto &[pair, Z] : a) {
      assert(!pair.second && pair.first.empty() && Z.m == 1);
      if (Z.any())
        assert(results.emplace(prefix, Z).second);
    }
    return;
  }
  // One distinguished packet per trace, then all-scalar traces.
  int k = min({degree(s), int(s.front()), high - int(special > 0)});
  if (k <= 0)
    return;
  Stage current, more, done;
  for (int r = 1; r <= k; r++) {
    bool valid = (r + int(special > 0)) % 2 == 0;
    auto run = [&](const Shape &t, const Open &z) {
      branch(s, t, z, r < k ? &more : nullptr, valid ? &done : nullptr);
    };
    if (r == 1)
      run(s, a);
    else
      for (auto &[t, z] : current)
        run(t, z);
    for (auto &[t, z] : done)
      circles(t, z, max(0, special - 1),
              special == 1 ? 14 : r + int(special > 0),
              prefix + "." + serial(t));
    done.clear();
    current.clear();
    current.swap(more);
  }
}
const Line &rear(const Shape &s, const Shape &t, const Shape &trail) {
  static map<tuple<Shape, Shape, Shape>, Line> memo;
  auto [it, fresh] = memo.try_emplace({s, t, trail});
  auto &out = it->second;
  if (!fresh)
    return out;
  Line z;
  for (auto &[q, g] : strip(s, t, sp))
    z[q + trail] = g.first;
  Vec order;
  for (int i = 0; i < len(trail); i++)
    order.push_back(2 + i);
  order.push_back(0);
  order.push_back(1);
  out = reorder(s, z, order);
  erase_if(out, [](auto &r) { return !r.second; });
  return out;
}
// Move one single behind the packets, then close the next with it.
void discard(const Shape &t, const Open &a, int i, bool first, Open &D) {
  Shape u = drop(t, i);
  for (auto &[pair, Z] : a) {
    auto &[trail, b] = pair;
    if (!Z.any())
      continue;
    auto f = one(t, b, i);
    for (auto [c, h, x, n] : index1(u, b).choices) {
      auto &maps = first ? rear(verts[c], verts[b], trail)
                         : retain(verts[c], verts[b], trail, true);
      if (maps.empty())
        continue;
      auto W = mm(f->E.row(x, n), Z);
      if (!W.any())
        continue;
      for (auto &[path, y] : maps)
        join_in(D, c, path, W, y);
    }
  }
}
// Taylor projection of two single slots after moving them past the tail.
int angle(const Step &p, const Step &v, const Step &q) {
  auto s = v.front(), t = p.front();
  assert(t == v.back() && q.front() == s);
  Step j = v;
  j.insert(j.end(), p.begin() + 1, p.end());
  auto z = move_blocks(s, joined(j, true), 2, degree(p.back()) - degree(t));
  Strip target;
  for (auto &[a, r] : joined(q, true))
    for (auto &[b, g] : strip(q.back(), p.back(), false))
      target[a + b] = {centre(r.first * g.first), centre(r.second * g.second)};
  int n = degree(t);
  int f = centre((n * (n - 1) / 2) * centre(ntab(s) * inv(ntab(t))));
  return centre(f * coeff(z, target, false));
}
void project(const Space &A, const Mat &X, const Shape &T) {
  for (auto &[w, rows] : A.places) {
    map<Step, Open> inputs, dest;
    for (auto &[key, f] : rows) {
      auto &[p, z] = key;
      auto &B = inputs[p];
      int i = id.at(z.front());
      Mat Y(f.n, N);
      for (auto &[o, g] : f.mix)
        Y.view().plus(X.row(o, f.n), g);
      for (auto &[trail, t] : joined(z, sp))
        join_in(B, i, trail, Y, t.first);
    }
    if (A.t == T)
      dest.swap(inputs);
    for (auto &[p, a] : inputs) {
      auto &t = p.front();
      for (int i : corners(t)) {
        auto r = drop(t, i);
        Open mid;
        for (int j : corners(r)) {
          auto s = drop(r, j);
          if (!horizontal(s, t) || !inside(s, T))
            continue;
          vector<pair<Step, int>> plan;
          for (auto &q : tracts(T, w, true))
            if (q.front() == s) {
              int f = angle(p, {s, r, t}, q);
              if (f)
                plan.push_back({q, f});
            }
          if (plan.empty())
            continue;
          if (mid.empty())
            discard(t, a, i, true, mid);
          Open end;
          discard(r, mid, j, false, end);
          for (auto &[q, f] : plan) {
            for (auto &[key, V] : end)
              join_in(dest[q], key.second, key.first, V, f);
          }
        }
      }
      cout << "peel " << serial(t) << " " << dest.size() << " cpu " << now()
           << " rss " << resident() << endl;
    }
    for (auto &[p, a] : dest) {
      string tag = serial(w);
      for (auto &t : p)
        tag += "-" + serial(t);
      circles(p.front(), a, len(w), 14, tag);
      cout << "sector " << tag << " rows " << results.size() << " cpu " << now()
           << " rss " << resident() << endl;
    }
  }
  ofstream f("coordinates");
  Mat V(results.size(), N);
  int i = 0;
  for (auto &[tag, X] : results) {
    f << tag;
    for (int x : X.buf)
      f << " " << x;
    f << "\n";
    V.row(i++, 1).assign(X);
  }
  f.close();
  int r = Factor(std::move(V)).r;
  cout << "projection-rank " << serial(A.t) << " " << r << " cpu " << now()
       << " rss " << resident() << endl;
}
int main(int argc, char **argv) {
  assert(argc == 5);
  P = atoi(argv[2]);
  readin(argv[1]);
  Shape t = shape(argv[3]);
  assert(t == shape("FEE") || t == shape("FDCA") || t == shape("FFCA"));
  N = atoi(argv[4]);
  assert(N > 0);
  int y = degree(t) - 2;
  Space A(t, y), B(t, y + 1);
  Mat X = test_space(A, B, false, N);
  assert(!mm(action(A, B, SPLIT), X).any());
  project(A, X, t == shape("FFCA") ? shape("FDCA") : t);
}
