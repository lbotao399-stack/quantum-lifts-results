#include <iomanip>
void qdump(const string &label, View a) {
  ofstream f(label);
  assert(f);
  f << a.m << " " << a.n << "\n";
  int count = 0, peak = 0;
  for (int i = 0; i < a.m; i++)
    for (int j = 0; j < a.n; j++)
      if (a[i][j] != 0) {
        f << i << " " << j << " " << a[i][j] << "\n";
        count++;
        peak = max(peak, int(mpz_sizeinbase(a[i][j].get_den_mpz_t(), 2)));
      }
  f.close();
  assert(f);
  cout << "rational " << label << " " << a.m << " " << a.n << " nnz " << count
       << " denominator bits " << peak << " cpu " << now() << " rss "
       << resident() << endl;
}
Mat qload(const string &label) {
  ifstream f(label);
  assert(f);
  int n, m, i, j;
  assert(f >> m >> n);
  Mat a(m, n);
  while (f >> i >> j)
    assert(f >> a[i][j]);
  assert(f.eof());
  return a;
}
