#include "solve.cpp"
#include "split.cpp"
#include <random>
using Mask = map<Shape, Vec>;
bool detail = false, verify = false, stats = false;
pair<Mat, Mat> project_rhs(Factor &, View);

void solve_open(View U, View D) { solve(U, D, false, false); }
#include <fstream>
static void save_mask(const string &fname, const Mask &mask, int r, int h) {
  ofstream out(fname + ".tmp");
  assert(out);
  out << r << " " << h << " " << mask.size() << "\n";
  for (auto &[w, X] : mask) {
    out << w.size() << " ";
    for (int v : w)
      out << v << " ";
    out << X.size();
    for (int v : X)
      out << " " << v;
    out << "\n";
  }
  out.close();
  assert(out);
  assert(!rename((fname + ".tmp").c_str(), fname.c_str()));
}
static bool load_mask(const string &fname, Mask &mask, int &r, int &h) {
  ifstream in(fname);
  if (!in)
    return false;
  int n;
  assert(in >> r >> h >> n);
  mask.clear();
  for (int i = 0; i < n; i++) {
    int k;
    assert(in >> k);
    Shape w;
    for (int j = 0; j < k; j++) {
      int v;
      assert(in >> v);
      w += char(v);
    }
    assert(in >> k);
    auto &z = mask[w];
    z.resize(k);
    for (auto &v : z)
      assert(in >> v);
  }
  string more;
  assert(!(in >> more) && in.eof());
  return true;
}
struct DSU {
  Vec parent;
  DSU(int n) : parent(series(n)) {}
  int get(int i) {
    while (parent[i] != i) {
      parent[i] = parent[parent[i]];
      i = parent[i];
    }
    return i;
  }
  void join(int a, int b) {
    int x = get(a), y = get(b);
    if (x != y)
      parent[max(x, y)] = min(x, y);
  }
};

static Vec complement(int n, const Vec &piv) {
  Vec v(n, 1), out;
  for (int a : piv) {
    assert(v.at(a));
    v[a] = 0;
  }
  for (int j = 0; j < n; j++)
    if (v[j])
      out.push_back(j);
  return out;
}
static bool later(const Shape &a, const Shape &b) {
  return lexicographical_compare(b.rbegin(), b.rend(), a.rbegin(), a.rend());
}
static void addcolumn(View dest, View source, const Vec &rows, int offset,
                      int sign = 1) {
  assert(source.m == int(rows.size()));
  for (int i = 0; i < source.m; i++) {
    if (sign == 1)
      copy_n(source[i], source.n, dest[rows[i]] + offset);
    else
      for (int j = 0; j < source.n; j++)
        dest[rows[i]][offset + j] = -source[i][j];
  }
}
// Emit the pair split in strided lines, without expanding spectators.

template <class Visitor>
static void each_pair(Splits &op, const Shape &w, const Shape &l,
                      Visitor visit) {
  assert(w == add_one(l, 2));
  int f = multiplicity(w, 2);
  auto &p = op.paths;
  auto &high = p.layout(l).entry;
  static byte1 onecell = 1;
  View delta{&onecell, 1, 1, 1};
  for (auto &[key, b] : p.layout(w).entry) {
    auto &[s, a] = key;
    auto &m = p.rest(s, a, w);
    struct Link {
      Position dst;
      int size;
      View A;
    };
    map<int, Link> table;
    for (auto &[head, d] : m.ranges) {
      auto &[u, c, k] = head;
      auto r = high.find({u, c});
      if (r == high.end())
        continue;
      auto &A = op.first_pair(s, a, u, c, k);
      if (!A.any())
        continue;
      table.emplace(d.x, Link{r->second, d.n, A.view()});
    }
    if (!m.unpacked) {
      for (auto &[off, t] : table) {
        assert(t.size == t.dst.h);
        for (int i = 0; i < t.size; i++) {
          if (m.E.n)
            visit(t.dst, b, f, t.A, i, 0, 1, m.E.row(off + i, 1));
          else
            visit(t.dst, b, f, t.A, i, off + i, 1, delta);
        }
      }
      continue;
    }
    for (auto &[end, v] : m.blocks)
      for (int i = 0; i < int(v.where.size()); i++) {
        auto it = table.upper_bound(v.where[i]);
        if (it == table.begin())
          continue;
        --it;
        auto &t = it->second;
        int row = v.where[i] - it->first;
        if (row >= t.size)
          continue;
        assert(row + v.width <= t.size);
        View line = v.core->E.n ? v.core->E.row(i, 1) : delta;
        int start = v.offset + (v.core->E.n ? 0 : i * v.width);
        for (int j = 0; j < v.width; j++)
          visit(t.dst, b, f, t.A, row + j, start + j, v.width, line);
      }
  }
}

struct Piece {
  Position a, b;
  int f;
  View P, R;
  int i, first, step;
};
struct Group {
  Vec rows, cols;
  vector<Piece> pieces;
  Vec piv;
  Mat kernel, solve;
};
#include "spill.inc"
struct Cut {
  int prior, width = 0, free, peak = 0, peakrows = 0;
  Vec piv;
  // Matrix solving all old and mixed directions and new pair directions
  Mat K, V;
  Cut() = default;
  Cut(Splits &op, const Shape &w, const Shape &l, const Vec &take, Mat &&B,
      bool need) {
    prior = B.n;
    const int m = B.m, n = take.size();
    DSU d(m + n);
    Vec where(op.paths.layout(w).size, -1);
    for (int j = 0; j < n; j++)
      where[take[j]] = j;
    vector<Piece> packets;
    if (n) {
      // All rows in one tail line and all available columns in a second
      // one remain a unit for purposes of finding disjoint blocks.
      map<int, Vec> anchors;
      each_pair(op, w, l,
                [&](Position a, Position b, int f, View A, int i, int first,
                    int step, View T) {
                  assert(A.m == a.n && A.n == b.n && T.m == 1 && i < a.h &&
                         first + (T.n - 1) * step < b.h);
                  auto &src = anchors[b.x];
                  if (src.empty()) {
                    src.resize(b.h, -1);
                    for (int j = 0; j < b.h; j++)
                      for (int k = 0; k < b.n; k++) {
                        int u = where[b.x + k * b.h + j];
                        if (u < 0)
                          continue;
                        if (src[j] < 0)
                          src[j] = m + u;
                        else
                          d.join(src[j], m + u);
                      }
                  }
                  bool touch = false;
                  for (int j = 0; j < T.n; j++)
                    if (T[0][j] && src[first + step * j] >= 0) {
                      int x = a.x + i;
                      if (!touch)
                        for (int k = 1; k < a.n; k++)
                          d.join(x, x + k * a.h);
                      touch = true;
                      d.join(x, src[first + step * j]);
                    }
                  if (touch)
                    packets.push_back({a, b, f, A, T, i, first, step});
                });
    }
    map<int, Group> sets;
    for (auto &q : packets)
      sets[d.get(q.a.x + q.i)].pieces.push_back(q);
    Vec ir(m, -1), ic(n, -1), loose;
    for (int j = 0; j < n; j++)
      sets[d.get(m + j)].cols.push_back(j);
    for (int i = 0; i < m; i++) {
      auto it = sets.find(d.get(i));
      if (it == sets.end())
        loose.push_back(i);
      else
        it->second.rows.push_back(i);
    }
    int total = 0, skipped = 0;
    for (auto &[id, g] : sets) {
      total += g.cols.size();
      int h = g.rows.size(), k = g.cols.size();
      peak = max(peak, k);
      peakrows = max(peakrows, h);
    }
    assert(total == n);
    if (stats || (detail && peak > 4500))
      printf("   pure %s %d x %d k%d max %d x %d blocks %zu live %zu\n",
             serial(w).c_str(), m, n, prior, peakrows, peak, sets.size(),
             active_bytes >> 20);
    mt19937 rng(4427u + unsigned(m + 6 * n));
    for (auto &[id, g] : sets) {
      int h = g.rows.size(), k = g.cols.size();
      bool use = k >= (getenv("STREAM") ? atoi(getenv("STREAM")) : 24000);
      if (!use && k >= 256)
        shuffle(g.cols.begin(), g.cols.end(), rng);
      // A row sample gives a rank lower bound. Saturation is separate.
      if (!verify && !getenv("ALLROWS") && k > 500 && h > k + 160 + k / 10 &&
          k + prior > 2000) {
        int t = min(h, k + 160 + k / (use ? 25 : 10) + prior);
        if (t < h) {
          shuffle(g.rows.begin(), g.rows.end(), rng);
          g.rows.resize(t);
          skipped += h - t;
          h = t;
          sort(g.rows.begin(), g.rows.end());
        }
      }
      for (int j = 0; j < h; j++)
        ir[g.rows[j]] = j;
      for (int j = 0; j < k; j++)
        ic[g.cols[j]] = j;
      if (use) {
        int panel = getenv("CHUNK") ? atoi(getenv("CHUNK")) : 1536;
        int r = streamed(g, take, where, ir, ic, B, piv, loose, panel, need);
        width += k - r;
        continue;
      }
      Mat M(h, k);
      for (const auto &p : g.pieces) {
        int z = p.f;
        auto &a = p.a, &b = p.b;
        for (int j = 0; j < b.n; j++) {
          for (int i = 0; i < a.n; i++)
            if (p.P[i][j]) {
              int row = ir[a.x + i * a.h + p.i];
              if (row < 0)
                continue;
              auto *d = M[row];
              int f = centre(z * p.P[i][j]);
              for (int l = 0; l < p.R.n; l++)
                if (p.R[0][l]) {
                  int u = where[b.x + j * b.h + p.first + p.step * l];
                  if (u < 0)
                    continue;
                  auto &v = d[ic[u]];
                  v = centre(v + f * p.R[0][l]);
                }
            }
        }
      }
      Factor F(std::move(M));
      auto [T, R] = project_rhs(F, select_rows(B, g.rows));
      for (int i = 0; i < F.r; i++) {
        piv.push_back(g.rows[F.rows[i]]);
        g.piv.push_back(g.cols[F.cols[i]]);
      }
      for (int i = F.r; i < h; i++) {
        int x = g.rows[F.rows[i]];
        loose.push_back(x);
        copy_n(R[i - F.r], prior, B[x]);
      }
      width += k - F.r;
      if (need) {
        g.solve = std::move(T);
        g.kernel = F.kernel();
      }
    }
    assert(int(loose.size() + piv.size()) + skipped == m);
    Factor L(select_rows(B, loose));
    B.clear();
    for (int i = 0; i < L.r; i++)
      piv.push_back(loose[L.rows[i]]);
    free = prior - L.r + width;
    assert(free + int(piv.size()) == n + prior);
    if (need) {
      K = L.kernel();
      L = Factor();
      int x = K.n;
      V = Mat(n, free);
      for (auto &[_, g] : sets) {
        addcolumn(V, mm(g.solve, K), g.piv, 0, -1);
        addcolumn(V, g.kernel, g.cols, x);
        x += g.kernel.n;
      }
      assert(x == free);
    }
  }
};
#include "restricted.inc"
#include "tape.inc"
struct Flow {
  int rank = 0, k = 0;
  Mask piv;
  // X holds the restrictions of the current kernel to source
  // packets whose coefficients can still occur in a later row.
  Flow(Splits &op, int y, Mask &old, bool expand = false) {
    vector<Snapshot> stack;
    Mat R;
    Matrices extra;
    if (expand) {
      extra = read_columns(op.paths, y);
      k = extra.begin()->second.n;
      R = eye(k);
    }
    auto &p = op.paths;
    auto lo = p.spaces(y), hi = p.spaces(y + 1);
    map<Shape, set<Shape>> links;
    Mask pending;
    Matrices X;
    int incoming = 0;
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
      bool need = expand || verify || l != order.back();
      Shape w = add_one(l, 2);
      Vec chosen;
      if (pending.count(w)) {
        assert(links[w].count(l));
        chosen = std::move(pending.at(w));
        pending.erase(w);
      }
      map<Shape, Vec> fresh;
      for (auto &[a, z] : pending)
        if (links[a].count(l)) {
          fresh.emplace(a, std::move(z));
          h += fresh[a].size();
        }
      double start = now();
      if (detail)
        printf(" next %s m%d h%d prior%d active%zu\n", serial(l).c_str(), m, h,
               k, active_bytes >> 20);
      Cut cut;
      Mat B(m, h);
      if (expand && k)
        addmul(B.col(0, k), extra.at(l), R);
      if (k) {
        // Accumulate right sides without a second full destination.
        // tensor_add needs contiguous rows. When more columns follow
        // the old ones, compute consecutive strips with their own stride.
        for (auto it = X.begin(); it != X.end();) {
          const auto &a = it->first;
          auto &J = it->second;
          auto &todo = links.at(a);
          if (!todo.count(l)) {
            ++it;
            continue;
          }
          restricted(op, a, l, J, B);
          if (!verify && todo.size() == 1)
            it = X.erase(it);
          else
            ++it;
          if (!verify && active_bytes > (1700ull << 20))
            for (auto &[key, v] : p.parts)
              v.tools.clear();
        }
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
      cut = Cut(op, w, l, chosen, std::move(B), need);

      if (expand) {
        if (!getenv("RANK_ONLY"))
          stack.emplace_back(k, w, chosen, fresh, cut);
        Mat S(R.m, cut.free);
        if (k && cut.K.n)
          addmul(S.col(0, cut.K.n), R, cut.K.row(0, k));
        R = std::move(S);
        printf(" possible %d of %d\n", Factor(Mat(R)).r, R.m);
      }
      piv[l] = std::move(cut.piv);
      rank += piv[l].size();
      if (detail && m > 100)
        printf(" %d %s m%d h%d n%zu end%d partial%d %.2fs wallcpu%.1f mem%ld\n",
               y, serial(l).c_str(), m, h, chosen.size(), cut.free, cut.width,
               now() - start, now(), resident());
      if (need) {
        for (auto &[a, Z] : links)
          Z.erase(l);
        for (auto it = X.begin(); it != X.end();) {
          if (!verify && links[it->first].empty()) {
            it = X.erase(it);
            continue;
          }
          Mat R(it->second.m, cut.free);
          if (k && cut.K.n)
            addmul(R.col(0, cut.K.n), it->second, cut.K.row(0, k));
          it->second = std::move(R);
          it++;
        }
        int offset = k;
        for (auto &[a, v] : fresh) {
          int r = v.size();
          if (verify || !links[a].empty()) {
            auto &R = X[a];
            R = Mat(lo[a], cut.free);
            addcolumn(R, cut.K.row(offset, r), v, 0);
          }
          offset += r;
        }
        if (!chosen.empty() && (verify || !links[w].empty())) {
          auto &Z = X[w];
          Z = Mat(lo.at(w), cut.free);
          addcolumn(Z, cut.V, chosen, 0);
        }
        if (verify)
          for (auto &u : order) {
            Mat M(hi[u], cut.free);
            for (auto &[a, Z] : X) {
              auto v = targets(a);
              if (find(v.begin(), v.end(), u) != v.end())
                op.apply(a, u, Z, M, false);
            }
            assert(!M.any());
            if (l == u)
              break;
          }
      }
      k = cut.free;
      for (auto &[key, item] : p.parts) {
        auto &w0 = get<2>(key);
        if (w0 == l || (links.count(w0) && links[w0].empty()))
          item.tools.clear();
      }
      if (!verify)
        for (auto it = p.parts.begin(); it != p.parts.end();) {
          auto &w0 = get<2>(it->first);
          if (links.count(w0) && links[w0].empty())
            it = p.parts.erase(it);
          else
            ++it;
        }
    }
    for (auto &[a, z] : pending)
      k += z.size();
    assert(rank + incoming + k == size_of(lo) + R.m);
    if (expand) {
      assert(R.n == k);
      printf("total %d + rank %d + free %d = %d + %d\n", incoming, rank, k,
             size_of(lo), R.m);
      if (!getenv("RANK_ONLY"))
        solve_check(op, y, extra, stack, R);
      else
        printf("relations %d from %d of %d\n", R.n, Factor(Mat(R)).r, R.m);
    }
  }
};
int main(int argc, char **argv) {
  assert(argc >= 3);
  read_tables(argv[1]);
  setvbuf(stdout, nullptr, _IOLBF, 0);
  detail = getenv("DETAIL");
  verify = getenv("CHECK");
  stats = getenv("PROFILE");
  frame_cap = size_t(getenv("FRAME_MIB") ? atoi(getenv("FRAME_MIB")) : 960)
              << 20;
  int start = 0;
  assert(fold && (unitary == 3 || unitary == 4));
  for (int i = 2; i < argc; i++)
    for (int b = start; b <= fold; b++) {
      if (getenv("SIGN_ONLY") && b != atoi(getenv("SIGN_ONLY")))
        continue;
      Shape t = argv[i];
      for (auto &c : t)
        c -= 64;
      double s = now();
      printf("start %s %d %.2f\n", argv[i], b, s);
      try {
        Vec v;
        Paths p(t, b);
        Splits op(p);

        Mask pivots;
        for (int y = 0; y <= degree(t); y++) {
          if (getenv("LAST_Y") && y > atoi(getenv("LAST_Y")))
            break;
          if (fold && y == degree(t) - 1 && info.at(t).terminal == 0) {
            auto a = info.at(t).counts[y], z = info.at(t).counts[y + 1];
            int h = (b ? a.second : a.first) - (y ? v[v.size() - 2] : 0) -
                    (b ? z.second : z.first);
            assert(h >= 0);
            v.insert(v.end(), {(b ? z.second : z.first), h, 0, 0});
            break;
          }
          string file = "piv." + string(argv[i]) + "." + to_string(b) + "." +
                        to_string(y);
          int r, h;
          if (!getenv("COLD") && load_mask(file, pivots, r, h)) {
            v.insert(v.end(), {r, h});
            printf("restored %d %d %d\n", y, r, h);
            continue;
          }
          printf("starting %d %.3f mem%zu\n", y, now(), active_bytes >> 20);
          if (getenv("AUGMENT") && atoi(getenv("AUGMENT")) == y) {
            Flow F(op, y, pivots, true);
            return 0;
          }
          Flow F(op, y, pivots);
          save_mask(file, F.piv, F.rank, F.k);
          printf("component %d %d %d %.1f %ld\n", y, F.rank, F.k, now(),
                 resident());
          v.insert(v.end(), {F.rank, F.k});
          pivots = std::move(F.piv);
          op.prune(y + 1);
          op.doubles.clear();
        }
        printf("row %s %d", argv[i], b);
        for (int x : v)
          printf(" %d", x);
        printf(" elapsed %.3f cpu %.3f peak %ld\n", now() - s, now(),
               resident());
      } catch (const bad_alloc &) {
        printf("over %s %d at %.2f rss %ld\n", argv[i], b, now(), resident());
        return 2;
      }
      flush_slots();
    }
}
