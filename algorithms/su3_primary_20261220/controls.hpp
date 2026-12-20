void controls() {
  int count = 0;
  auto test = [&](Word u, Word v, int y, int expected) {
    Shape t = u.back();
    Paths p(t, bottom(y));
    auto b = p.spaces(y);
    assert(v.back() == t);
    Mat X = gather(evaluateRecipe(u, y)), Y = gather(evaluateRecipe(v, y));
    Mat G = Wick(p).weight(b, Y);
    int z = mm(tr(X), G)[0][0];
    printf("test %s %d %d %d\n", serial(t).c_str(), y, z, centre(expected));
    assert(z == centre(expected));
    ++count;
  };
  for (int k = 2; k <= 3; k++) {
    int x = k == 2 ? 16 : 40;
    Word a = {Shape(1, k)};
    test(a, a, k, x);
    for (int i = 1; i <= 5; i++) {
      a.push_back(Shape(1, k) + Shape(i, 1));
      x = mod(x * i * (k + i));
      test(a, a, k, x);
    }
  }
  Word x = {decode("B"), decode("D"), decode("F")};
  Word y = {decode("C"), decode("F")};
  test(x, x, 6, 46080);
  test(x, y, 6, 1920);
  test(y, y, 6, 6800);
  printf("verified %d normalizations\n", count);
}
