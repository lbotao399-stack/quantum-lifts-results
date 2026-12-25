// Direct integer action of the joined Gram on [-numerator;
// denominator*identity]. No FLINT routines and no Schur complement in this
// review.
#include <cassert>
#include <fstream>
#include <iostream>
#include <sstream>
#include <vector>
#include <gmpxx.h>
using namespace std;
int main(int argc, char **argv) {
  assert(argc == 3);
  ifstream in(argv[1]), data(argv[2]);
  int n, r, l, h;
  assert(in >> n >> r >> l >> h);
  int m = r + l, k = h - l;
  int factor;
  mpz_class d, u;
  assert(data >> factor >> d && d > 0);
  int prev = -1;
  for (int i = 0; i < r; i++) {
    int x, y;
    assert(in >> x && data >> y && x == y && x > prev);
    prev = x;
  }
  vector<mpz_class> v((m + k) * k), y(v.size());
  for (int i = 0; i < m * k; i++) {
    assert(data >> u);
    v[i] = -u;
  }
  for (int i = 0; i < k; i++)
    v[(m + i) * k + i] = d;
  string s;
  getline(in, s);
  auto pos = in.tellg();
  mpz_class unit = 1;
  int count = 0;
  for (int pass = 0; pass < 2; pass++) {
    in.clear();
    in.seekg(pos);
    for (int i = 0; i < m + k; i++) {
      assert(getline(in, s));
      istringstream row(s);
      int j = -1;
      while (true) {
        int t;
        if (!(row >> t)) {
          assert(row.eof());
          break;
        }
        assert(t > j && t <= i);
        j = t;
        mpq_class a;
        assert(row >> a && a != 0);
        if (pass == 0) {
          mpz_lcm(unit.get_mpz_t(), unit.get_mpz_t(), a.get_den_mpz_t());
          continue;
        }
        mpz_divexact(u.get_mpz_t(), unit.get_mpz_t(), a.get_den_mpz_t());
        u *= a.get_num();
        for (int z = 0; z < k; z++) {
          mpz_addmul(y[i * k + z].get_mpz_t(), u.get_mpz_t(),
                     v[j * k + z].get_mpz_t());
          if (i != j)
            mpz_addmul(y[j * k + z].get_mpz_t(), u.get_mpz_t(),
                       v[i * k + z].get_mpz_t());
        }
        count++;
      }
      assert(j == i);
    }
    assert(!(in >> s));
  }
  for (int i = 0; i < m * k; i++)
    assert(y[i] == 0);
  for (int i = m * k; i < (m + k) * k; i++) {
    mpq_class a;
    assert(data >> a && a * factor * unit * d == y[i]);
  }
  assert(!(data >> s));
  cout << count << " terms, " << m * k << " zeros, " << k * k
       << " exact physical entries" << endl;
}
