using Zint = mpz_class;
void zprod(View c, View a, View b, const Q &f) {
  vector<Zint> r(a.m, 1), s(b.n, 1);
  int m = a.m, n = b.n, u = a.n;
  for (int i = 0; i < m; i++)
    for (int k = 0; k < u; k++)
      if (a[i][k] != 0)
        mpz_lcm(r[i].get_mpz_t(), r[i].get_mpz_t(), a[i][k].get_den_mpz_t());
  for (int k = 0; k < u; k++)
    for (int j = 0; j < n; j++)
      if (b[k][j] != 0)
        mpz_lcm(s[j].get_mpz_t(), s[j].get_mpz_t(), b[k][j].get_den_mpz_t());
  vector<vector<pair<int, Zint>>> B(u);
  for (int k = 0; k < u; k++)
    for (int j = 0; j < n; j++)
      if (b[k][j] != 0) {
        Zint y;
        mpz_divexact(y.get_mpz_t(), s[j].get_mpz_t(), b[k][j].get_den_mpz_t());
        y *= b[k][j].get_num();
        B[k].emplace_back(j, std::move(y));
      }
  vector<Zint> v(n);
  for (int i = 0; i < m; i++) {
    for (int k = 0; k < u; k++)
      if (a[i][k] != 0) {
        Zint x;
        mpz_divexact(x.get_mpz_t(), r[i].get_mpz_t(), a[i][k].get_den_mpz_t());
        x *= a[i][k].get_num();
        for (auto &[j, y] : B[k])
          mpz_addmul(v[j].get_mpz_t(), x.get_mpz_t(), y.get_mpz_t());
      }
    for (int j = 0; j < n; j++)
      if (v[j] != 0) {
        Q w(v[j], r[i] * s[j]);
        w.canonicalize();
        c[i][j] += f * w;
        v[j] = 0;
      }
  }
}
