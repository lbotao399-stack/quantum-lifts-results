#include "endpoints.hpp"
#include <fstream>
#include <random>
void solve_open(View U, View D);
static map<string, int> &rank_plan() {
  static map<string, int> known;
  if (known.empty() && getenv("SIZES")) {
    ifstream file(getenv("SIZES"));
    assert(file);
    string key;
    int r;
    while (file >> key >> r)
      assert(known.emplace(key, r).second);
    assert(file.eof());
  }
  return known;
}

#include <sys/stat.h>
#include <unistd.h>
static void load_rest(FILE *f, int off, Rest &out) {
  int k;
  assert(fread(&k, sizeof k, 1, f) == 1 && k >= 0 && k <= off);
  out.n = k;
  const size_t count = k && k < off ? size_t(off) * k : 0;
  const size_t total = sizeof k + 2 * count;
  struct stat sb;
  assert(!fstat(fileno(f), &sb) && sb.st_size == (off_t)total);
  if (count) {
    if (total >= (1u << 19)) {
      auto p =
          (byte1 *)mmap(nullptr, total, PROT_READ, MAP_PRIVATE, fileno(f), 0);
      assert(p != MAP_FAILED);
      shared_ptr<byte1> data(
          p, [total](byte1 *ptr) { assert(!munmap(ptr, total)); });
      out.E.m = off;
      out.E.n = k;
      out.E.backing = shared_ptr<byte1>(data, p + sizeof k);
      out.D.m = k;
      out.D.n = off;
      out.D.backing = shared_ptr<byte1>(data, p + sizeof k + count);
    } else {
      out.E = Mat(off, k);
      out.D = Mat(k, off);
      assert(fread(out.E[0], 1, count, f) == count &&
             fread(out.D[0], 1, count, f) == count);
    }
  }
  assert(!fclose(f));
}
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
        if (nodes[b].dist < len(w) + p.spare)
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

// Factor the equal leading block by its endpoint.  Each spectator coordinate
// carries an identical copy of the preceding projection.
static void grouped_rest(Paths &p, Rest &out, const Shape &s, int a,
                         const Shape &w, int mult, int off) {
  Shape group = w.substr(0, mult);
  Shape rem = w.substr(mult);
  set<Key> ends;
  for (auto &[head, d] : out.ranges) {
    auto &[u, b, h] = head;
    auto &ch = p.rest(u, b, w.substr(1));
    if (mult == 2) {
      for (auto &[last, R] : ch.ranges)
        ends.emplace(get<0>(last), get<1>(last));
    } else
      for (auto &[last, R] : ch.blocks)
        ends.insert(last);
  }
  out.unpacked = off;
  for (auto &[v, c] : ends) {
    auto &post = p.rest(v, c, rem);
    assert(post.n);
    auto &ptr = p.factors[{v, c}];
    if (!ptr) {
      ptr = make_unique<Paths>(v, c);
      ptr->spare = degree(p.t) - degree(v);
    }
    Paths &P = *ptr;
    Rest &m = P.rest(s, a, group);
    if (!m.n)
      continue;
    auto &B = out.blocks[{v, c}];
    B.offset = out.n;
    B.core = &m;
    B.width = post.n;
    out.n += m.n * B.width;
    int raw = m.E.m ? m.E.m : m.n;
    B.where.resize(raw, -1);
    for (auto &[first, d] : m.ranges) {
      auto &[u, b, h] = first;
      auto &ch = p.rest(u, b, w.substr(1));
      auto dest = out.ranges.at(first);
      if (mult == 2) {
        Rest &second = P.rest(u, b, group.substr(1));
        for (auto &[leaf, r] : second.ranges) {
          auto z = ch.ranges.at(leaf);
          assert(z.n == B.width && r.n == 1);
          B.where[d.x + r.x] = dest.x + z.x;
        }
      } else {
        auto &blk = ch.blocks.at({v, c});
        assert(blk.core->n == d.n && blk.width == B.width);
        for (int k = 0; k < d.n; k++)
          B.where[d.x + k] = dest.x + blk.offset + k * B.width;
      }
    }
    for (auto x : B.where)
      assert(0 <= x && x + B.width <= off);
  }
}
// The original two-sided pull is needed only on small controls
// or when we use a leading letter directly.
static void inflate(Rest &m) {
  if (!m.unpacked || !m.n || m.E.n)
    return;
  m.E = Mat(m.unpacked, m.n);
  m.D = Mat(m.n, m.unpacked);
  for (auto &[end, b] : m.blocks) {
    auto &p = *b.core;
    for (int i = 0; i < int(b.where.size()); i++)
      for (int k = 0; k < p.n; k++) {
        int e = p.E.n ? p.E[i][k] : int(i == k);
        int d = p.D.n ? p.D[k][i] : int(i == k);
        if (e || d)
          for (int j = 0; j < b.width; j++) {
            int x = b.where[i] + j, y = b.offset + k * b.width + j;
            m.E[x][y] = e;
            m.D[y][x] = d;
          }
      }
  }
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
  if (nodes[a].dist > len(w) + spare)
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
  if (factor_runs && mult < len(w)) {
    grouped_rest(*this, out, s, a, w, mult, off);
    return out;
  }
  // Coordinates with the first letter free and the remaining letters
  // already projected. Compress the swap of the first two positions.

  bool cached = (off >= 410 && getenv("SU_RUNS") && mult == len(w));
  string file;
  if (cached) {
    file = string(getenv("SU_RUNS")) + "/" + serial(t) + "-" + to_string(goal) +
           "-" + serial(s) + "-" + to_string(a) + "-" + serial(w) + "-" +
           to_string(off);
    if (FILE *f = fopen(file.c_str(), "rb")) {
      load_rest(f, off, out);
      return out;
    }
  }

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
  auto rectangle = [&](bool rowsOnly, const Vec &selected) {
    int h = int(selected.size());
    Mat Z(rowsOnly ? h : off, rowsOnly ? off : h);
    Vec pos(off + 1);
    for (int i : selected)
      pos[i + 1]++;
    for (int i = 1; i <= off; i++)
      pos[i] += pos[i - 1];
    for (int i = 0; i < h; i++) {
      assert(pos[selected[i]] == i);
      if (rowsOnly)
        Z[i][selected[i]] = 1;
      else
        Z[selected[i]][i] = 1;
    }
    for (auto &[v, items] : list) {
      struct Tile {
        int first, dim;
        Vec pick;
        Mat block;
      };
      vector<Tile> blocks;
      for (auto &q : items) {
        auto range = q.first;
        int lo = pos[range.x], hi = pos[range.x + range.n];
        Tile p{lo, hi - lo, {}, {}};
        if (lo < hi) {
          for (int i = lo; i < hi; i++)
            p.pick.push_back(selected[i] - range.x);
          auto &a = q.sub->E, &b = q.sub->D;
          if (rowsOnly && b.n)
            p.block = select_rows(b.col(q.second.x, q.second.n), p.pick);
          if (!rowsOnly && a.n)
            p.block = select_cols(a.row(q.second.x, q.second.n), p.pick);
        }
        blocks.push_back(std::move(p));
      }
      for (int ix = 0; ix < int(items.size()); ix++)
        for (int iy = 0; iy < int(items.size()); iy++) {
          auto &t0 = blocks[rowsOnly ? iy : ix];
          if (!t0.dim)
            continue;
          auto &x = items[ix], &y = items[iy];
          int f = centre(swap_entry(s, a, v.first, v.second, i, i, x.x, y.x) *
                         factor);
          if (!f)
            continue;
          auto l = y.first, k = x.first;
          int n = x.second.n;
          assert(n == y.second.n);
          auto &E = x.sub->E, &D = y.sub->D;
          if (rowsOnly) {
            auto V = Z.sub(t0.first, k.x, t0.dim, k.n);
            if (D.n) {
              if (E.n)
                addmul(V, t0.block, E.row(x.second.x, n), f);
              else
                V.col(x.second.x, n).plus(t0.block, f);
            } else
              for (int j = 0; j < t0.dim; j++) {
                int z = t0.pick[j] - y.second.x;
                if (z < 0 || z >= n)
                  continue;
                if (E.n)
                  V.row(j, 1).plus(E.row(x.second.x + z, 1), f);
                else
                  V[j][x.second.x + z] = centre(V[j][x.second.x + z] + f);
              }
          } else {
            auto V = Z.sub(l.x, t0.first, l.n, t0.dim);
            if (E.n) {
              if (D.n)
                addmul(V, D.col(y.second.x, n), t0.block, f);
              else
                V.row(y.second.x, n).plus(t0.block, f);
            } else
              for (int j = 0; j < t0.dim; j++) {
                int z = t0.pick[j] - x.second.x;
                if (z < 0 || z >= n)
                  continue;
                if (D.n)
                  V.col(j, 1).plus(D.col(y.second.x + z, 1), f);
                else
                  V[y.second.x + z][j] = centre(V[y.second.x + z][j] + f);
              }
          }
        }
    }
    return scale(std::move(Z), inv(mult));
  };
  int known = -1;
  string key = serial(t) + "-" + to_string(goal) + "-" + serial(s) + "-" +
               to_string(a) + "-" + serial(w) + "-" + to_string(off);
  if (off >= 600 && mult == len(w)) {
    auto &lookup = rank_plan();
    auto it = lookup.find(key);
    if (it != lookup.end())
      known = it->second;
  }
  if (known >= 0) {
    assert(known <= off);
    out.n = known;
    int h = min(off, known + 32 + known / 20);
    if (known > 0 && known < off)
      for (;;) {
        Vec pick = series(off);
        mt19937 rng(902701u + off + h);
        shuffle(pick.begin(), pick.end(), rng);
        pick.resize(h);
        sort(pick.begin(), pick.end());
        Factor F(rectangle(true, pick));
        assert(F.r <= known);
        if (F.r != known) {
          assert(h < off);
          if (off > 3500)
            printf("more rows %s %d %d %d\n", key.c_str(), h, F.r, known);
          h = min(off, h * 5 / 4 + 32);
          continue;
        }
        Mat U = F.upper(false);
        for (int j = 0; j < known; j++)
          fill_n(F.A[j], F.cols[j], 0);
        solve_open(U, F.A.row(0, known));
        F.A.m = known;
        F.A.buf.resize(size_t(known) * off);
        out.D = std::move(F.A);
        U.clear();
        out.E = rectangle(false, F.cols);
        assert(mm(out.D, out.E).view().isId());
        break;
      }
    if (off > 7500)
      printf("rectangle %s rank %d %d live%zu\n", key.c_str(), known, h,
             active_bytes >> 20);
  } else {
    Mat M = rectangle(true, series(off));
    project(M, out);
  }
  if (cached) {
    auto tmp = file + ".part";
    FILE *f = fopen(tmp.c_str(), "wb");
    assert(f);
    assert(fwrite(&out.n, sizeof(int), 1, f) == 1);
    for (auto X : {&out.E, &out.D})
      if (X->size())
        assert(fwrite(X->buf.data(), 1, X->size(), f) == X->size());
    assert(!fclose(f) && !rename(tmp.c_str(), file.c_str()));
    out.E.clear();
    out.D.clear();
    f = fopen(file.c_str(), "rb");
    assert(f);
    load_rest(f, off, out);
  }
  return out;
}

const Tools &Paths::pull(const Shape &s, int a, const Shape &w, int j) {
  Rest &m = rest(s, a, w);
  inflate(m);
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
        if (nodes[a].dist > len(w) + spare)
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

// Locate one occurrence of size j in an already sorted list.
// Consecutive equal blocks have already been projected.

static Mat embed(const Rest &m, View A) {
  if (m.unpacked && !m.E.n) {
    assert(m.n == A.m);
    Mat Y(m.unpacked, A.n);
    for (auto &[end, b] : m.blocks) {
      auto &q = *b.core;
      Mat in;
      View V = A.row(b.offset, b.width * q.n);
      if (V.ld != V.n) {
        in = Mat(V);
        V = in;
      }
      View X{V.a, q.n, A.n * b.width, A.n * b.width};
      Mat W;
      if (q.E.n) {
        W = mm(q.E, X);
        X = W;
      }
      assert(X.m == int(b.where.size()));
      for (int i = 0; i < X.m; i++)
        copy_n(X[i], X.n, Y[b.where[i]]);
    }
    return Y;
  }
  if (!m.E.n)
    return Mat(A);
  return mm(m.E, A);
}
static Mat compress(const Rest &m, Mat &&A) {
  if (m.unpacked && !m.E.n) {
    assert(A.m == m.unpacked);
    Mat Y(m.n, A.n);
    for (auto &[end, b] : m.blocks) {
      auto &q = *b.core;
      Mat X(b.where.size(), A.n * b.width);
      for (int i = 0; i < X.m; i++)
        copy_n(A[b.where[i]], X.n, X[i]);
      View V{Y[b.offset], q.n, X.n, X.n};
      if (q.D.n)
        addmul(V, q.D, X);
      else
        V.assign(X);
    }
    return Y;
  }
  if (!m.D.n)
    return std::move(A);
  return mm(m.D, A);
}
static int rows(const Rest &m) {
  return m.unpacked ? m.unpacked : (m.D.n ? m.D.n : m.n);
}

static int threshold = getenv("THRESH") ? atoi(getenv("THRESH")) : 850;

Panel expand_edge(Paths &p, const Shape &s, int a, const Shape &w, int j,
                  View X) {
  auto &m = p.rest(s, a, w);
  assert(m.n == X.m && m.n);
  Panel output;
  int i = w.front();
  if (i != j && m.n <= threshold) {
    const auto &edges = p.edge(s, a, w, j, false);
    for (auto &[key, z] : edges) {
      if (z.E.any())
        output[key] = mm(z.E, X);
    }
    return output;
  }
  Mat A = embed(m, X);
  if (i == j) {
    for (auto &[q, d] : m.ranges) {
      View block = A.row(d.x, d.n);
      if (block.any())
        output[q] = Mat(block);
    }
    return output;
  }
  Shape rem = remove_one(w, j);
  struct Entry {
    Mid x;
    Mat X;
  };
  map<Key, vector<Entry>> byleaf;
  for (auto &[q, d] : m.ranges) {
    auto &[u, b, h] = q;
    View M = A.row(d.x, d.n);
    if (!M.any())
      continue;
    auto tmp = expand_edge(p, u, b, w.substr(1), j, M);
    for (auto &[head, block] : tmp) {
      auto &[v, c, k] = head;
      byleaf[{v, c}].push_back({{u, b, h, k}, std::move(block)});
    }
  }
  A.clear();
  next(p, s, a, Shape(1, char(j)) + rem, [&](const Shape &u, int b, int h) {
    auto &r = p.rest(u, b, rem);
    if (!r.n)
      return;
    Mat B(rows(r), X.n);
    bool touched = false;
    for (auto &[head, d] : r.ranges) {
      auto &[v, c, g] = head;
      auto found = byleaf.find({v, c});
      if (found == byleaf.end())
        continue;
      for (auto &x : found->second) {
        int f = swap_entry(s, a, v, c, i, j, x.x, {u, b, h, g});
        if (!f)
          continue;
        B.row(d.x, d.n).plus(x.X, f);
        touched = true;
      }
    }
    if (touched)
      output[{u, b, h}] = compress(r, std::move(B));
  });
  return output;
}
Mat fold_edge(Paths &p, const Shape &s, int a, const Shape &w, int j,
              const Panel &input, int cols) {
  auto &m = p.rest(s, a, w);
  if (!m.n || input.empty())
    return Mat(m.n, cols);
  int i = w.front();
  if (i != j && m.n <= threshold) {
    const auto &edges = p.edge(s, a, w, j, true);
    Mat T(m.n, cols);
    for (auto &[key, B] : input) {
      auto it = edges.find(key);
      if (it != edges.end() && it->second.D.any())
        addmul(T, it->second.D, B);
    }
    return T;
  }
  Mat A(rows(m), cols);
  if (i == j) {
    for (auto &[q, B] : input) {
      auto found = m.ranges.find(q);
      if (found == m.ranges.end())
        continue;
      auto d = found->second;
      A.row(d.x, d.n).assign(B);
    }
    return compress(m, std::move(A));
  }
  Shape rem = remove_one(w, j);
  struct Entry {
    Mid x;
    Mat X;
  };
  map<Key, vector<Entry>> byleaf;
  for (auto &[head, B] : input) {
    auto &[u, b, h] = head;
    if (nodes[b].dist > len(rem))
      continue;
    auto &r = p.rest(u, b, rem);
    if (!r.n)
      continue;
    assert(r.n == B.m && cols == B.n);
    Mat Y = embed(r, B);
    for (auto &[key, d] : r.ranges) {
      auto &[v, c, g] = key;
      if (Y.row(d.x, d.n).any())
        byleaf[{v, c}].push_back({{u, b, h, g}, Mat(Y.row(d.x, d.n))});
    }
  }
  for (auto &[q, d] : m.ranges) {
    auto &[u, b, h] = q;
    Panel in;
    for (auto &[last, list] : byleaf) {
      auto &[v, c] = last;
      if (!vertical(u, v))
        continue;
      for (int k = 0; k < nodes[b].count(c); k++) {
        Mat Z;
        for (auto &x : list) {
          int f = swap_entry(s, a, v, c, j, i, x.x, {u, b, h, k});
          if (!f)
            continue;
          if (!Z.m)
            Z = Mat(x.X.m, cols);
          Z.view().plus(x.X, f);
        }
        if (Z.m)
          in[{v, c, k}] = std::move(Z);
      }
    }
    if (!in.empty())
      A.row(d.x, d.n).assign(fold_edge(p, u, b, w.substr(1), j, in, cols));
  }
  return compress(m, std::move(A));
}

// Scatter an interval of enlarged coordinates through D, or through E^t.
// Interval boundaries coincide with first-edge boundaries.
static Mat compressed_panel(const Rest &m, View A, int start, bool covector) {
  assert(m.unpacked && A.m + start <= m.unpacked);
  Mat Y(m.n, A.n);
  for (auto &[end, b] : m.blocks) {
    auto &q = *b.core;
    Vec which;
    for (int i = 0; i < int(b.where.size()); i++) {
      int s = b.where[i] - start;
      if (s >= 0 && s < A.m) {
        assert(s + b.width <= A.m);
        which.push_back(i);
      }
    }
    if (which.empty())
      continue;
    if (!q.E.m) {
      for (int i : which)
        Y.row(b.offset + i * b.width, b.width)
            .assign(A.row(b.where[i] - start, b.width));
      continue;
    }
    Mat X(which.size(), A.n * b.width);
    for (int i = 0; i < X.m; i++) {
      View V{X[i], b.width, A.n, A.n};
      V.assign(A.row(b.where[which[i]] - start, b.width));
    }
    View V{Y[b.offset], q.n, X.n, X.n};
    Mat T = covector ? tr(select_rows(q.E, which)) : select_cols(q.D, which);
    addmul(V, T, X);
  }
  return Y;
}

// Select one orientation of the pull through a sorted run.
// Compare with the expanded two-sided pull on the control diagrams.
const Tools &Paths::edge(const Shape &s, int a, const Shape &w, int j,
                         bool reverse) {
  Rest &m = rest(s, a, w);
  int i = w.front();
  if (i == j)
    return pull(s, a, w, j);
  auto [it, added] = m.tools.try_emplace(reverse ? -j : j + 80);
  auto &out = it->second;
  if (!m.n || !added)
    return out;
  Shape rem = remove_one(w, j);
  struct Slice {
    Mid x;
    Mat B;
    int off;
  };
  map<Key, vector<Slice>> bucket;
  for (auto &[head, r] : m.ranges) {
    auto &[u, b, h] = head;
    for (auto &[second, g] : edge(u, b, w.substr(1), j, reverse)) {
      auto &[v, c, k] = second;
      Mat X;
      if (!reverse) {
        if (!g.E.any())
          continue;
        if (m.unpacked)
          X = tr(compressed_panel(m, tr(g.E), r.x, true));
        else if (m.E.n)
          X = mm(g.E, m.E.row(r.x, r.n));
        else
          X = Mat(g.E);
      } else {
        if (!g.D.any())
          continue;
        if (m.unpacked)
          X = compressed_panel(m, g.D, r.x, false);
        else if (m.D.n)
          X = mm(m.D.col(r.x, r.n), g.D);
        else
          X = Mat(g.D);
      }
      bucket[{v, c}].push_back(
          {{u, b, h, k}, std::move(X), (m.unpacked || m.E.n) ? 0 : r.x});
    }
  }
  next(*this, s, a, Shape(1, char(j)) + rem, [&](const Shape &u, int b, int h) {
    auto &r = rest(u, b, rem);
    if (!r.n)
      return;
    int n = rows(r);
    Mat X(reverse ? m.n : n, reverse ? n : m.n);
    for (auto &[second, d] : r.ranges) {
      auto &[v, c, g] = second;
      auto t = bucket.find({v, c});
      if (t == bucket.end())
        continue;
      Mid y = {u, b, h, g};
      for (auto &x : t->second) {
        if (!reverse) {
          int f = swap_entry(s, a, v, c, i, j, x.x, y);
          if (f)
            X.sub(d.x, x.off, d.n, x.B.n).plus(x.B, f);
        } else {
          int f = swap_entry(s, a, v, c, j, i, y, x.x);
          if (f)
            X.sub(x.off, d.x, x.B.m, d.n).plus(x.B, f);
        }
      }
    }
    auto &z = out[{u, b, h}];
    if (!reverse)
      z.E = r.unpacked ? compressed_panel(r, X, 0, false)
            : r.D.n    ? mm(r.D, X)
                       : std::move(X);
    else
      z.D = r.unpacked ? tr(compressed_panel(r, tr(X), 0, true))
            : r.E.n    ? mm(X, r.E)
                       : std::move(X);
  });
  if (getenv("CHECK")) {
    auto &old = pull(s, a, w, j);
    assert(old.size() == out.size());
    for (auto &[h, g] : old) {
      assert((reverse ? g.D : g.E).buf ==
             (reverse ? out.at(h).D : out.at(h).E).buf);
    }
  }
  return out;
}
