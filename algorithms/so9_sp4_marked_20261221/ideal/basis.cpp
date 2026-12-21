#include "colour.cpp"
const Letters &tracts(Shape t, Shape w, bool anti) {
  using Ref = tuple<Shape, Shape, bool>;
  static map<Ref, Letters> memo;
  auto [it, fresh] = memo.try_emplace({t, w, anti});
  auto &v = it->second;
  if (fresh) {
    if (!len(w))
      v.push_back({t});
    else {
      for (auto &u : back(t, w.back(), anti))
        for (auto p : tracts(u, w.substr(0, len(w) - 1), anti)) {
          p.push_back(t);
          v.push_back(p);
        }
    }
  }
  return v;
}
using Combo = pair<Step, Step>;
int change(const Step &t, const Step &u, bool anti) {
  assert(t.size() == 3 && u.size() == 3 && t.back() == u.back() &&
         t.front() == u.front());
  auto &s = t.front();
  auto &v = t.back();
  Line v0 = move_blocks(s, joined(t, anti), 2, 2);
  return coeff(v0, joined(u, anti), true);
}
struct Form {
  int offset, n;
  vector<Pair> mix;
};
struct Space {
  Shape t;
  int y, n = 0;
  map<Shape, map<Combo, Form>> places;
  explicit Space(Shape x, int l) : t(x), y(l) {
    if (degree(t) - y == 0)
      stage({});
    else if (degree(t) - y == 1)
      stage(Shape(1, 2));
    else if (degree(t) - y == 2) {
      stage(Shape(1, 3));
      stage(Shape(2, 2));
    } else
      assert(false);
    cout << "space " << serial(t) << " " << y << " " << n << " cpu " << now()
         << " rss " << resident() << endl;
  }
  void stage(Shape w) {
    auto &terms = places[w];
    Shape v(len(w), 2);
    for (auto &e : last.at(y)) {
      map<pair<Shape, Shape>, vector<Combo>> grouped;
      for (auto &z : tracts(e, v, sp)) {
        auto &b = z.front();
        if (!id.count(b))
          continue;
        for (auto &p : tracts(t, w, true)) {
          auto &s = p.front();
          if (info.count(s) && dim(s, id.at(b)))
            grouped[{s, b}].push_back({p, z});
        }
      }
      for (auto &[key, g] : grouped) {
        int m = dim(key.first, id.at(key.second)), d = g.size();
        Mat Z = eye(d);
        if (w == Shape(2, 2)) {
          for (int i = 0; i < d; i++)
            for (int j = 0; j < d; j++) {
              int x = change(g[i].first, g[j].first, true);
              int k = x * change(g[i].second, g[j].second, sp);
              Z[j][i] = centre((Z[j][i] - k) * inv(2));
            }
          assert(mm(Z, Z).buf == Z.buf);
          Z = select_cols(Z, Factor(Mat(Z)).cols);
        }
        for (int i = 0; i < d; i++) {
          vector<Pair> a;
          for (int j = 0; j < Z.n; j++)
            if (Z[i][j])
              a.emplace_back(n + j * m, Z[i][j]);
          if (!a.empty())
            assert(terms.emplace(g[i], Form{n, m, a}).second);
        }
        n += Z.n * m;
      }
    }
  }
};
using BranchList = map<pair<Shape, Shape>, map<Step, map<Step, const Form *>>>;
BranchList groupby(const Space &x, Shape w, int r) {
  BranchList out;
  for (auto &[q, f] : x.places.at(w)) {
    auto &[p, z] = q;
    for (auto t : tracts(p.front(), Shape(r, 1), true))
      for (auto c : tracts(z.front(), Shape(r, 2), sp)) {
        bool ok = true;
        for (int i = 0; i < r; i++)
          if (!id.count(c[i]) || !info.count(t[i]) || !dim(t[i], id.at(c[i])))
            ok = false;
        if (!ok)
          continue;
        Step h = t, b = c;
        h.insert(h.end(), p.begin() + 1, p.end());
        b.insert(b.end(), z.begin() + 1, z.end());
        assert((out[{t[0], c[0]}][h].emplace(b, &f).second));
      }
  }
  return out;
}
// First r letters are pulled out of the symmetric prefix.
Mat pulled(const Step &t, const Step &c, int r) {
  if (!r)
    return {};
  assert(r == 1);
  int i = which(t[0], t[1]), b = id.at(c[1]), a = id.at(c[0]);
  auto e = one(t[1], b, i);
  int k = index1(t[0], b).find(a, 0);
  assert(k >= 0);
  return scale(Mat(e->E.row(k, dim(t[0], a))), ntab(t[0]) * inv(ntab(t[1])));
}
Mat pushed(const Step &t, const Step &c, int r) {
  Mat z;
  for (int i = 1; i <= r; i++) {
    int b = id.at(c[i]), a = id.at(c[i - 1]);
    auto f = one(t[i], b, which(t[i - 1], t[i]));
    auto x = single(f, t[i - 1], a, b, 0);
    z = i == 1 ? Mat(x) : mm(x, z);
  }
  return z;
}
