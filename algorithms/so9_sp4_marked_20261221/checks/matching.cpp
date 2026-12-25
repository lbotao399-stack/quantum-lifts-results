// Compare contraction and exchange against every labelled matching, without
// adjoint projections.
#include "../ideal/colour.cpp"
Line clean(Line v) {
  erase_if(v, [](auto &p) { return !p.second; });
  return v;
}
Line standard(int n) {
  Line v{{{}, 1}};
  for (int j = 0; j < n; j++) {
    Line next;
    for (auto &[w, x] : v) {
      auto s = finish({}, w);
      for (auto &[t, h] : open_edge(s))
        next[w + edge(s, t)] = centre(h * x);
    }
    v.swap(next);
  }
  return v;
}
Line orbit(const Vec &p, const Line &m) {
  Vec order(p.size(), -1);
  int n = 0;
  for (int i = 0; i < int(p.size()); i++)
    if (i < p[i]) {
      order[i] = n++;
      order[p[i]] = n++;
    }
  int s = 1;
  if (!sp)
    for (int i = 0; i < n; i++)
      for (int j = 0; j < i; j++)
        if (order[j] > order[i])
          s = -s;
  auto a = reorder({}, m, order);
  for (auto &[k, x] : a)
    x *= s;
  return clean(a);
}
Line contract(const Line &v, int n) {
  Line ans;
  for (auto &[w, x] : v) {
    auto original = finish({}, w);
    auto l = w.substr(0, 2 * n - 2);
    auto p = finish({}, l);
    if (!group(p))
      continue;
    assert(edge(p, original) == w.substr(2 * n - 2));
    int i = w[2 * n - 2];
    int h = centre((width(p, i) - i - (sp ? 8 : 9)) *
                   canonical(original).dual.at(p));
    for (auto &[t, b] : open_edge(p)) {
      auto u = l + edge(p, t);
      ans[u] = centre(ans[u] + centre(x * h) * b);
    }
  }
  return clean(ans);
}
int main(int argc, char **argv) {
  assert(argc == 3);
  sp = string(argv[1]) == "C";
  P = atoi(argv[2]);
  for (int n = 1; n <= 5; n++) {
    int tested = 0;
    auto m = standard(n);
    Vec p(2 * n, -1);
    auto go = [&](auto &&self, int i) -> void {
      while (i < 2 * n && p[i] >= 0)
        i++;
      if (i < 2 * n) {
        for (int j = i + 1; j < 2 * n; j++)
          if (p[j] == -1) {
            p[j] = i;
            p[i] = j;
            self(self, i + 1);
            p[i] = p[j] = -1;
          }
        return;
      }
      int a = 2 * n - 2, b = a + 1, x = p[a], y = p[b];
      auto v = orbit(p, m);
      Vec q = p;
      if (x != b) {
        q[x] = b;
        q[y] = a;
        q[a] = y;
        q[b] = x;
      }
      auto z = orbit(q, m);
      if (!sp)
        for (auto &[h, k] : z)
          k = -k;
      assert(clean(swaprow({}, v, a)) == z);
      q = p;
      if (x != b) {
        q[a] = b;
        q[b] = a;
        q[x] = y;
        q[y] = x;
      }
      auto r = orbit(q, m);
      int h = (x == b) ? (sp ? -8 : -9) : (sp ? 1 : -1);
      for (auto &[u, f] : r)
        f = centre(f * h);
      assert(r == contract(v, n));
      tested++;
    };
    go(go, 0);
    cout << argv[1] << " " << P << " edges " << n << " labelled " << tested
         << endl;
  }
}
