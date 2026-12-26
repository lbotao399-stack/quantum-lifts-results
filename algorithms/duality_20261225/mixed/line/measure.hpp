Step parse_path(string s) {
  istringstream f(s);
  string x;
  Step p;
  while (f >> x)
    p.push_back(shape(x));
  return p;
}
Mat small_profile(const Space &A, View x, string file) {
  ifstream data(file);
  assert(data);
  vector<Mat> rows;
  map<pair<Step, Step>, map<int, Mat>> coeffs;
  string line;
  while (getline(data, line)) {
    istringstream f(line);
    string label, s;
    f >> label;
    assert(label == "BB");
    getline(f, s, '/');
    auto q = parse_path(s);
    getline(f, s, '/');
    auto p = parse_path(s);
    getline(f, s);
    auto path = parse_path(s);
    assert(q.back() == A.t && p.front() == q.front() &&
           path.back() == p.back());
    auto [pos, fresh] = coeffs.try_emplace({q, p});
    auto &partial = pos->second;
    if (fresh)
      for (auto &[key, v] : A.places.at(Shape(2, 2))) {
        if (key.first != q)
          continue;
        auto &b = key.second;
        bool ok = true;
        for (int i = 0; i <= 2; i++)
          if (!info.count(p[i]) || !id.count(b[i]) || !dim(p[i], id.at(b[i])))
            ok = false;
        if (!ok)
          continue;
        auto z = readBlock(v, x);
        if (!z.any())
          continue;
        int j = id.at(b.back());
        auto &dest =
            partial.try_emplace(j, dim(p.back(), j), z.n).first->second;
        addmul(dest, pushed(p, b, 2), z);
      }
    Mat row(1, x.n);
    for (auto &[c, z] : partial)
      if (z.any())
        addmul(row, profile(path, c), z);
    rows.push_back(std::move(row));
  }
  return rowStack(rows, x.n);
}
