#include <sstream>
Shape decode(Shape t) {
  for (auto &h : t)
    h -= 'A' - 1;
  return t;
}
Step parse(const string &s) {
  istringstream a(s);
  Step res;
  string x;
  while (a >> x)
    res.push_back(decode(x));
  return res;
}
Mat appendPower(const Shape &s, const Shape &t, const Mat &v) {
  if (s.empty())
    return Mat(gen.at(degree(t)));
  Paths q(s, 0), p(t, 0);
  auto a = scatter(v, q.spaces(degree(s)));
  int k = degree(t) - degree(s);
  auto &g = gen.at(k);
  auto b = p.spaces(degree(t));
  Mat out(size_of(b), v.n);
  for (int i = 0; i < g.m; i++)
    if (g[i][0]) {
      auto z = zeros(b, v.n);
      multiply(q, p, degree(s), k, i, a, z);
      out.view().plus(gather(z), g[i][0]);
    }
  return out;
}
struct ScalarFrame {
  vector<Step> keys;
  Mat data;
};
const ScalarFrame &powers(const Shape &t) {
  static map<Shape, ScalarFrame> hist;
  auto [it, added] = hist.try_emplace(t);
  auto &r = it->second;
  if (!added)
    return r;
  if (t.empty()) {
    r.data = eye(1);
    r.keys = {{Shape{}}};
    return r;
  }
  r.data = Mat(dim(t, 0), 0);
  if (!r.data.m)
    return r;
  int n = degree(t);
  for (auto &s : diagrams) {
    int h = degree(s), k = n - h;
    if (k < 2 || k % 2 || !horizontal(s, t))
      continue;
    if (k == 2 && (t.back() < 2 || drop(drop(t, len(t) - 1), len(t) - 1) != s))
      continue;
    auto &z = powers(s);
    Vec take;
    for (int i = 0; i < z.data.n; i++) {
      Step u = z.keys[i];
      if (u.size() > 1 && k < degree(s) - degree(u[u.size() - 2]))
        continue;
      if (k == 2)
        u = {t};
      else
        u.push_back(t);
      r.keys.push_back(u);
      take.push_back(i);
    }
    if (!take.empty())
      r.data = hcat(r.data, appendPower(s, t, select_cols(z.data, take)));
  }
  if (len(t) == 1) {
    if (n == 2)
      r.keys.push_back({t});
    else
      r.keys.push_back({Shape{}, t});
    r.data = hcat(r.data, gen.at(n));
  }
  int rk = Factor(Mat(r.data)).r;
  if (rk != r.data.m)
    cerr << "scalar " << serial(t) << " " << r.data.m << " " << r.data.n << " "
         << rk << endl;
  assert(rk == r.data.m);
  return r;
}
Mat powerRow(const Step &u) {
  static map<Step, Mat> memo;
  auto [it, fresh] = memo.try_emplace(u);
  auto &r = it->second;
  if (!fresh)
    return r;
  auto &t = u.back();
  auto &f = powers(t);
  if (!f.data.m)
    return r = Mat(1, 0);
  Mat c(1, f.data.n);
  for (int i = 0; i < c.n; i++) {
    auto &v = f.keys[i];
    if (u.size() != v.size() || u.front() != v.front())
      continue;
    Q k = int(u == v);
    if (u.size() == 3 && degree(v[1]) - degree(v[0]) == 4 &&
        degree(t) - degree(v[1]) == 4) {
      k = centre(k + coeff(reorder(v.front(),
                                   [&]() {
                                     Line w;
                                     for (auto &[p, g] :
                                          lift(v[0], v[1], t, false, false))
                                       w[p] = g.first;
                                     return w;
                                   }(),
                                   {4, 5, 6, 7, 0, 1, 2, 3}),
                           lift(u[0], u[1], t, false, false), false));
    }
    c[0][i] = k;
  }
  auto piv = Factor(Mat(f.data)).cols;
  r = mm(select_cols(c, piv), invert(select_cols(f.data, piv)));
  assert(mm(r, f.data).buf == c.buf);
  return r;
}
Mat pullrow(Paths &p, const Matrices &a, int n, const Step &q, const Step &z) {
  Shape w(2, 2);
  auto &s = q[0];
  auto &h = q[1];
  auto &x = z[1];
  auto &r = z[2];
  Mat out(dim(r, 0), n);
  if (!out.m)
    return out;
  auto f = one(r, 0, which(x, r));
  for (auto &[k, pos] : p.layout(w).entry) {
    auto &[u, b] = k;
    if (u != s)
      continue;
    auto L = a.at(w).row(pos.x, pos.size());
    for (auto &[tag, g] : p.pull(u, b, w, 2)) {
      auto &[l, d, i] = tag;
      if (h != l || !dim(x, d))
        continue;
      assert(g.E.m == 1 && g.E.n == pos.h);
      auto M =
          mm(single(f, x, d, 0, 0), single(one(x, d, which(s, x)), s, b, d, i));
      tensor_add(out, L, 1, M, g.E);
    }
  }
  return out;
}
void probe(Paths &p, const Matrices &a, int n) {
  string t = serial(p.t);
  ifstream f("../" + t + ".in");
  assert(f);
  string line;
  map<pair<Step, Step>, Mat> cache;
  Mat all(0, n);
  vector<Mat> rows;
  ofstream rec(t + ".meta");
  while (getline(f, line)) {
    istringstream q(line);
    string tag;
    q >> tag;
    if (tag != "BB")
      continue;
    string b;
    getline(q, b, '/');
    auto h = parse(b);
    getline(q, b, '/');
    auto z = parse(b);
    getline(q, b);
    auto v = parse(b);
    if (v.size() > 1 && degree(v[1]) - degree(v[0]) != 4)
      continue;
    auto [it, fresh] = cache.try_emplace({h, z});
    if (fresh)
      it->second = pullrow(p, a, n, h, z);
    auto val = mm(powerRow(v), it->second);
    rec << serial(v[0]) << " " << v.size() << " " << serial(z.back()) << " "
        << ntab(z.back()) << endl;
    rows.push_back(std::move(val));
  }
  all = Mat(rows.size(), n);
  for (int i = 0; i < all.m; i++)
    all.row(i, 1).assign(rows[i]);
  writefile(t + ".phi", all);
  if (t != "DCCB") {
    auto ht = decode("DCCB");
    Paths q(ht, 0);
    auto space = q.spaces(10);
    int n = size_of(space);
    auto src = scatter(eye(n), space);
    auto d = p.spaces(12);
    Mat out(size_of(d), n);
    for (int i = 0; i < gen.at(2).m; i++)
      if (gen.at(2)[i][0]) {
        auto dst = zeros(d, n);
        multiply(q, p, 10, 2, i, src, dst);
        out.view().plus(gather(dst), gen.at(2)[i][0]);
      }
    writefile(t + ".cup", out);
    static bool second = false;
    if (!second) {
      second = true;
      probe(q, src, n);
    }
  }
}
