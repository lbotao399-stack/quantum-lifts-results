using Labels = vector<Step>;
const Labels &profiles(const Shape &t) {
  static map<Shape, Labels> memo;
  auto [it, fresh] = memo.try_emplace(t);
  auto &z = it->second;
  if (fresh) {
    if (allEven(t))
      z.push_back({t});
    if (degree(t) >= 4)
      for (auto &s : back(t, 4, false))
        if (allEven(s)) {
          z.push_back({s, t});
        }
    if (degree(t) >= 8)
      for (auto &u : back(t, 4, false))
        for (auto &s : back(u, 4, false))
          if (allEven(s))
            z.push_back({s, u, t});
    if (degree(t) == 6 && len(t) == 1)
      z.push_back({{}, t});
    if (degree(t) >= 8)
      for (auto &s : back(t, 2, false))
        for (auto v : profiles(s)) {
          if (v.front().empty() && v.size() >= 2 && degree(v[1]) == 6) {
            v.push_back(t);
            z.push_back(v);
          }
        }
  }
  return z;
}
const Mat &profile(const Step &path, int c) {
  static map<pair<Step, int>, Mat> data;
  auto [it, fresh] = data.try_emplace({path, c});
  auto &v = it->second;
  auto &t = path.back();
  if (!fresh)
    return v;
  if (path.size() == 1)
    return v = pairsOnly(t, c);
  auto u = path;
  u.pop_back();
  auto &s = u.back();
  int k = degree(t) - degree(s);
  v = Mat(1, dim(t, c));
  if (group(verts[c]))
    sequences(t, c, s, {}, [&](const Step &p, int a, const Mat &m, int z) {
      if (!m.n)
        return;
      int x = correlation(p, cyclic(k));
      if (x)
        addmul(v, profile(u, a), m, centre(x * z));
    });
  return v;
}
vector<Step> descendants(const Shape &s, int k) {
  if (!k)
    return {{s}};
  vector<Step> out;
  for (int i = 0; i <= len(s); i++)
    if (!i || width(s, i - 1) > width(s, i)) {
      auto a = s;
      if (i == len(s))
        a += char(0);
      a[i]++;
      for (auto p : descendants(a, k - 1)) {
        p.insert(p.begin(), s);
        out.push_back(p);
      }
    }
  return out;
}
Mat readsym(const Space &A, View x, string name) {
  ofstream log(name);
  vector<Mat> rows;
  for (auto &[w, tbl] : A.places) {
    map<Step, map<Step, const Form *>> terms;
    for (auto &[key, f] : tbl)
      terms[key.first][key.second] = &f;
    for (auto &q : tracts(A.t, w, true)) {
      int k = len(w);
      auto &s = q.front();
      auto &sections = terms[q];
      for (auto p : descendants(s, k)) {
        auto &t = p.back();
        if (profiles(t).empty())
          continue;
        map<int, Mat> partial;
        for (auto &[b, f] : sections) {
          int j = id.at(b.back());
          bool ok = true;
          for (int i = 0; i <= k; i++)
            if (!info.count(p[i]) || !id.count(b[i]) || !dim(p[i], id.at(b[i])))
              ok = false;
          if (!ok)
            continue;
          Mat z = readBlock(*f, x);
          if (k)
            z = mm(pushed(p, b, k), z);
          auto [it, added] = partial.try_emplace(j, z.m, z.n);
          it->second.view().plus(z);
        }
        for (auto &path : profiles(t)) {

          log << serial(w) << " ";
          for (auto &u : q)
            log << serial(u) << " ";
          log << "/ ";
          for (auto &u : p)
            log << serial(u) << " ";
          log << "/ ";
          for (auto &u : path)
            log << serial(u) << " ";
          log << endl;
          Mat row(1, x.n);
          for (auto &[c, z] : partial)
            if (z.any())
              addmul(row, profile(path, c), z, 1);
          rows.push_back(std::move(row));
        }
      }
    }
  }
  return rowStack(rows, x.n);
}
