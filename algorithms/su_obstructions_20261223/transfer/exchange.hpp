static map<Shape, int> input_state(const Strip &raw) {
  PathsState v;
  for (auto &[w, e] : raw)
    v[w] = e.first;
  return v;
}
static void adjacent(PathsState &v, const Shape &s, int k) {
  PathsState next;
  for (auto &[q, f] : v)
    if (f) {
      int x = q.at(k), y = q.at(k + 1);
      int d = width(s, y) - y - width(s, x) + x + (x == y);
      for (int u = 0; u < k; u++)
        d += (q[u] == y) - (q[u] == x);
      int b = inv(d);
      next[q] = centre(next[q] + f * b);
      if (abs(d) > 1) {
        Shape t = q;
        swap(t[k], t[k + 1]);
        next[t] = centre(next[t] + f * (1 - b));
      }
    }
  v.swap(next);
}
