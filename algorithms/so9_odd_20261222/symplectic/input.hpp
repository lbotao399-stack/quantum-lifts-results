// From the unrestricted scalar inputs remove the long hook and the
// unmarked quadratic in each quadratic-hook coefficient.
Lifted &one(const Part &t) {
  auto [it, fresh] = covers.try_emplace(t);
  auto &out = it->second;
  if (!fresh)
    return out;
  assert(degree(t) == length0 + 1);
  auto &p = readplane(t, 1);
  using Slot = pair<Part, int>;
  map<Slot, int> D;
  int rows = p.n();
  for (auto &[k, S] : parents_of(t, 1, 4))
    for (auto &s : S) {
      if (!filesystem::exists(fname(s, 0, "base")))
        continue;
      auto &m = readplane(s, 0);
      if (!m.h())
        continue;
      for (int j = 0; j < hook(s, t, 1).n(); j++) {
        D[{s, j}] = rows;
        rows += m.h();
      }
    }
  Mat X(rows, 0);
  for (int i = 0; i < len(t); i++)
    for (int j = i + 1; j < len(t); j++) {
      auto a = t;
      --a[i];
      --a[j];
      if (!is_sorted(a.rbegin(), a.rend()))
        continue;
      while (!a.empty() && !a.back())
        a.pop_back();
      for (int k = 0; k <= len(a); k++) {
        if (k && width(a, k - 1) <= width(a, k))
          continue;
        auto s = a;
        if (k == len(a))
          s += char(0);
        s[k]++;
        if (!filesystem::exists(fname(s, 0, "base")))
          continue;
        auto &m = readplane(s, 0);
        if (!m.h())
          continue;
        auto Y = changeSlot(s, a, t, unpack(m.w, m.R));
        Mat Q(rows, m.h());
        Q.row(0, p.n()).assign(pack(p.w, Y.raw, m.h()));
        for (auto &[key, C] : Y.closed) {
          auto &b = readplane(key.first, 0);
          auto T = pack(b.w, C, m.h());
          auto K = mm(b.L, T);
          assert(mm(b.R, K).buf == T.buf);
          if (b.h())
            Q.row(D.at(key), b.h()).assign(K);
        }
        X = hcat(X, Q);
      }
    }
  if (!X.n)
    return out;
  auto R = X.row(p.n(), rows - p.n());
  assert(Factor(Mat(R)).r == R.m);
  Mat T(0, X.n);
  int bound = 0;
  for (auto &[key, pos] : D) {
    auto &s = key.first;
    auto &b = readplane(s, 0);
    if (degree(s) == length0 - 4) {
      T = tr(hcat(tr(T), tr(X.row(pos, b.h()))));
      bound += b.h();
      continue;
    }
    assert(degree(s) == length0 - 2);
    if (length0 == 12)
      continue;
    for (auto &[q, z] : b.w)
      if (!packet(q).second.empty()) {
        auto B = mm(b.R.row(z.x, z.n), X.row(pos, b.h()));
        T = tr(hcat(tr(T), tr(B)));
      }
    for (auto &u : remove_boxes(s, 2))
      if (filesystem::exists(fname(u, 0, "base")))
        bound += readplane(u, 0).h();
  }
  Factor F{Mat(T)};
  assert(F.r == bound);
  auto K = F.kernel();
  auto Y = mm(X, K);
  out.n = K.n;
  cout << "input " << serial(t) << " first " << X.n << " hooks " << R.m
       << " bound " << bound << " constrained " << F.r << endl;
  if (!out.n)
    return out;
  out.x = unpack(p.w, Y.row(0, p.n()));
  for (auto &[key, pos] : D) {
    auto &b = readplane(key.first, 0);
    auto Z = mm(b.R, Y.row(pos, b.h()));
    if (Z.any()) {
      assert(degree(key.first) == length0 - 2);
      for (auto &[q, z] : b.w)
        if (!packet(q).second.empty())
          assert(!Z.row(z.x, z.n).any());
      out.closed[key] = unpack(b.w, Z);
    }
  }
  return out;
}
