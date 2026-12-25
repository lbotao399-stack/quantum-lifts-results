#include "sym.hpp"
#include <random>
map<int, vector<Shape>> admissible;
Space ideal(const Shape &t, int y) {
  swap(last, admissible);
  Space a(t, y);
  swap(last, admissible);
  return a;
}
void start(char **argv) {
  P = atoi(argv[2]);
  readin(argv[1]);
  for (auto &[y, v] : last)
    for (auto &t : v)
      if (t[0] >= 8)
        admissible[y].push_back(t);
}
Mat readBlock(const Form &f, View a) {
  Mat out(f.n, a.n);
  for (auto [offset, k] : f.mix)
    out.view().plus(a.row(offset, f.n), k);
  return out;
}
Mat insub(const Space &x, const Space &y, View a) {
  Mat val(y.n, a.n);
  for (auto &[w, l] : x.places)
    for (auto &[k, f] : l) {
      auto &h = y.places.at(w).at(k);
      assert(h.n == f.n && h.mix.size() == f.mix.size());
      for (int j = 0; j < int(f.mix.size()); j++) {
        assert(f.mix[j].second == h.mix[j].second);
        val.row(h.mix[j].first, f.n).assign(a.row(f.mix[j].first, f.n));
      }
    }
  return val;
}
Mat reduceOutput(const Space &y, map<Combo, Mat> &raw, int n) {
  Mat val(y.n, n);
  for (auto &[w, tbl] : y.places) {
    map<int, vector<Combo>> groups;
    for (auto &[v, f] : tbl)
      groups[f.offset].push_back(v);
    for (auto &[offset, G] : groups) {
      int h = tbl.at(G[0]).n, d = int(G.size());
      Mat m(d, d), z(d * h, n);
      int count = 0;
      for (int i = 0; i < d; i++) {
        auto &v = G[i];
        auto &f = tbl.at(v);
        for (auto [a, b] : f.mix) {
          assert((a - offset) % h == 0);
          int j = (a - offset) / h;
          assert(j >= 0 && j < d);
          m[i][j] = b;
          count = max(count, j + 1);
        }
        if (raw.count(v))
          z.row(i * h, h).assign(raw.at(v));
      }
      if (!z.any())
        continue;
      Factor fact(tr(m.col(0, count)));
      assert(fact.r == count);
      auto wgt = invert(select_rows(m.col(0, count), fact.cols));
      for (int i = 0; i < count; i++)
        for (int j = 0; j < count; j++)
          if (wgt[i][j])
            val.row(offset + i * h, h)
                .plus(z.row(fact.cols[j] * h, h), wgt[i][j]);
      for (int i = 0; i < d; i++) {
        auto q = readBlock(tbl.at(G[i]), val);
        q.view().plus(z.row(i * h, h), -1);
        assert(!q.any());
      }
    }
  }
  return val;
}
// Append a quadratic trace after the nonsingletons, then bring it up to the
// prefix.
const Kernel &extraColour(const Step &u) {
  static map<Step, Kernel> memo;
  auto [it, fresh] = memo.try_emplace(u);
  auto &r = it->second;
  if (fresh) {
    auto v = expand(joined(u, sp));
    auto &t = u.back(), &s = u.front();
    int d = degree(t) - degree(s);
    Bundle parts;
    for (auto &[b, g] : open_edge(t))
      for (auto &[c, h] : open_edge(b))
        for (auto &[a, k] : v)
          parts[c][a + edge(t, b) + edge(b, c)] = centre(centre(g * h) * k);
    Vec perm = {d, d + 2, d + 3, d + 1};
    for (int i = 0; i < d; i++)
      perm.push_back(i);
    for (auto &[c, line] : parts)
      line = reorder(s, line, perm);
    r = collect_colour(s, parts);
  }
  return r;
}
const map<Step, int> &extraSlots(const Step &p, const Shape &T, bool hook) {
  static map<tuple<Step, Shape, bool>, map<Step, int>> memo;
  auto [it, fresh] = memo.try_emplace({p, T, hook});
  auto &r = it->second;
  if (fresh) {
    Shape s = p.front(), t = p.back();
    if (hook) {
      assert(t == shape("CCC") && T == shape("DCCB") && s == t);
      r[{t, shape("CCCA"), T}] = 1;
      return r;
    }
    int d = degree(t) - degree(s);
    assert(horizontal(t, T) && degree(T) - degree(t) == 2);
    Step q = p;
    q.push_back(T);
    Line a;
    for (auto &[v, f] : joined(p, true))
      for (auto &[w, h] : strip(t, T, false))
        a[v + w] = centre(f.first * h.first);
    Vec perm = {d, d + 1};
    for (int i = 0; i < d; i++)
      perm.push_back(i);
    a = reorder(s, a, perm);
    for (auto &[v, k] : a)
      if (k) {
        Step b{s};
        for (int i : {0, 1})
          b.push_back(finish(b.back(), v.substr(i, 1)));
        int pos = 2, x = k;
        for (int j = 1; j < int(p.size()); j++) {
          int h = degree(p[j]) - degree(p[j - 1]);
          auto w = v.substr(pos, h);
          auto u = finish(b.back(), w);
          if (!vertical(b.back(), u)) {
            x = 0;
            break;
          }
          x = centre(x * strip(b.back(), u, true).at(w).second);
          b.push_back(u);
          pos += h;
        }
        if (x)
          r[b] = centre(r[b] + x);
      }
  }
  return r;
}
Mat cup(const Space &x, const Space &y, View a, bool hook = false) {
  assert(a.m == x.n && y.y == x.y + 2);
  map<Combo, Mat> raw;
  for (auto &[w, tbl] : x.places) {
    auto &to = y.places.at(hook ? Shape(1, 2) : w);
    for (auto &[key, f] : tbl) {
      auto [p, u] = key;
      auto b = readBlock(f, a);
      if (!b.any())
        continue;
      for (auto &[q, g] : extraSlots(p, y.t, hook))
        if (g)
          for (auto &[v, h] : extraColour(u))
            if (h) {
              Combo finish{{q.begin() + (hook ? 1 : 2), q.end()},
                           {v.begin() + (hook ? 1 : 2), v.end()}};
              auto dst = to.find(finish);
              if (dst == to.end())
                continue;
              bool supported = true;
              for (int i = 1; i <= (hook ? 1 : 2); i++)
                if (!id.count(v[i]) || !info.count(q[i]) ||
                    !dim(q[i], id.at(v[i])))
                  supported = false;
              if (!supported)
                continue;
              auto [it, fresh] = raw.try_emplace(finish, dst->second.n, a.n);
              Mat z = pushed(q, v, hook ? 1 : 2);
              addmul(it->second, z, b, centre(g * h));
            }
    }
  }
  return reduceOutput(y, raw, a.n);
}
int rankOf(View a) {
  if (!a.m || !a.n)
    return 0;
  return Factor(Mat(a)).r;
}
void same(View a, View b) {
  Mat z(a);
  z.view().plus(b, -1);
  if (z.any())
    cerr << "mismatch " << z.m << " " << z.n << " " << rankOf(z) << endl;
  assert(!z.any());
}
Mat solve(View M, View y) {
  Factor F(tr(M));
  Mat x = F.dual(Mat(M.n - F.r, y.n), select_rows(y, F.cols));
  same(mm(M, x), y);
  return x;
}
Mat randomKer(View M, int n) {
  static mt19937 rng(19419);
  Factor F(tr(M));
  Mat s(M.n - F.r, n);
  for (auto &b : s.buf)
    b = centre(rng() % P);
  auto x = F.dual(s, Mat(F.r, n));
  assert(!mm(M, x).any());
  return x;
}
Mat vstack(View x, View y) {
  assert(x.n == y.n);
  Mat z(x.m + y.m, x.n);
  z.row(0, x.m).assign(x);
  z.row(x.m, y.m).assign(y);
  return z;
}
Mat ann(View A) { return tr(Factor(tr(A)).kernel()); }
Mat additional(View A, View b) {
  Mat z = hcat(A, b);
  Factor f{Mat(z)};
  Vec v;
  for (int k : f.cols)
    if (k >= A.n)
      v.push_back(k - A.n);
  return select_cols(b, v);
}
void mark(string s, View a) {
  cout << s << " " << a.m << " " << a.n << " rank " << rankOf(a) << " cpu "
       << now() << " rss " << resident() << endl;
}
