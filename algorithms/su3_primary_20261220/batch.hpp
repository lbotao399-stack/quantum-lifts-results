// Compute the needed operations once per incidence of two branching diagrams.
Mat prescribed(Paths &p, int y, const vector<Word> &paths) {
  using Request = pair<Shape, int>;
  using Link = pair<Request, Request>;
  map<Request, map<Word, int>> labels;
  map<int, set<Request>> levels;
  map<Request, set<Request>> parents, children;
  map<Link, vector<Pair>> links;
  set<Word> seen;
  for (auto w : paths) {
    int m = y;
    assert(w.back() == p.t);
    while (seen.insert(w).second) {
      Shape t = w.back();
      Request v{t, m};
      levels[degree(t)].insert(v);
      int n = int(labels[v].size());
      labels[v].try_emplace(w, n);
      int j = labels[v].at(w);
      if (w.size() == 1)
        break;
      w.pop_back();
      int d = degree(t) - degree(w.back());
      assert(d >= 1 && d <= 3);
      if (d > 1)
        m -= d;
      Request u{w.back(), m};
      n = int(labels[u].size());
      labels[u].try_emplace(w, n);
      int i = labels[u].at(w);
      parents[v].insert(u);
      children[u].insert(v);
      links[{u, v}].emplace_back(i, j);
    }
  }
  map<Request, unique_ptr<Paths>> partial;
  map<Request, Matrices> values;
  Request final{p.t, y};
  for (auto &[degree0, systems] : levels)
    for (auto &v : systems) {
      auto &[t, b] = v;
      if (v != final)
        partial[v] = make_unique<Paths>(t, bottom(b));
      Paths &T = v == final ? p : *partial.at(v);
      auto &R = values[v];
      auto dims = T.spaces(b);
      R = zeros(dims, labels.at(v).size());
      if (parents[v].empty()) {
        assert(len(t) == 1 && degree0 == b && (b == 2 || b == 3) &&
               size_of(dims) == 1);
        assert(labels[v].size() == 1);
        R.begin()->second[0][0] = coupling[b];
      }
      for (auto &u : parents[v]) {
        Paths &S = *partial.at(u);
        auto &rows = links.at({u, v});
        int k = degree0 - degree(u.first);
        Matrices src, dst = zeros(dims, rows.size());
        Vec order;
        for (auto [i, j] : rows)
          order.push_back(i);
        for (auto &[w, X] : values.at(u))
          src[w] = select_cols(X, order);
        multiply(S, T, u.second, k, 0, src, dst);
        for (auto &[w, X] : dst)
          for (int q = 0; q < int(rows.size()); q++)
            R.at(w)
                .col(rows[q].second, 1)
                .assign(scale(Mat(X.col(q, 1)), k == 1 ? Q(1) : coupling[k]));
        assert(children[u].erase(v) == 1);
        if (children[u].empty()) {
          partial.erase(u);
          values.erase(u);
        }
      }
      printf("route %s %d %zu %.3f %ld\n", serial(t).c_str(), b,
             labels[v].size(), now(), resident());
    }
  assert(values.size() == 1 && partial.empty());
  Vec cols;
  for (auto &w : paths)
    cols.push_back(labels.at(final).at(w));
  return select_cols(gather(values.at(final)), cols);
}
