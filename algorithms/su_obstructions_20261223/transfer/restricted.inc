static void restricted(Splits &op, const Shape &a, const Shape &l, View J,
                       View B) {
  int h = J.n, m = B.m;
  int last = 0;
  for (int i = 0; i < J.m && last < h; i++)
    for (int j = h - 1; j >= last; j--)
      if (J[i][j]) {
        last = j + 1;
        break;
      }
  if (!last)
    return;
  bool profile = detail && (m >= 25000 || J.m >= 25000);
  if (profile)
    printf(" applying %s to %s width %d of %d rows%d t%.2f mem%zu\n",
           serial(a).c_str(), serial(l).c_str(), last, h, J.m, now(),
           active_bytes >> 20);
  const int slab = getenv("SLAB") ? atoi(getenv("SLAB")) : 384;
  for (int first = 0; first < last; first += slab) {
    int width = min(last - first, slab);
    if (!J.col(first, width).any())
      continue;
    if (width == J.n && width == B.n)
      op.apply(a, l, J, B, false);
    else {
      Mat V(J.col(first, width)), Y(m, width);
      op.apply(a, l, V, Y, false);
      B.col(first, width).plus(Y);
    }
    if (profile && last > slab)
      printf("   panel %d of %d t%.2f live%zu\n", first + width, last, now(),
             active_bytes >> 20);
    if (active_bytes > (size_t(2150) << 20))
      for (auto &[key, v] : op.paths.parts)
        v.tools.clear();
  }
}
