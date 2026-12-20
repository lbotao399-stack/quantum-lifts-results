#include "field.hpp"
#include <gmpxx.h>
#include <iostream>
#include <fstream>
#include <string>
#include <ctime>
#include <sys/resource.h>
using namespace std;
using Z = mpz_class;
using Entry = pair<int, Z>;
using Row = vector<Entry>;
using Block = vector<Z>;
inline int reduce(const Z &z) {
  return centre(int(mpz_fdiv_ui(z.get_mpz_t(), P)));
}
inline size_t bits(const Z &z) { return mpz_sizeinbase(z.get_mpz_t(), 2); }
inline double cpu() { return double(clock()) / CLOCKS_PER_SEC; }
long resident() {
  struct rusage u;
  getrusage(RUSAGE_SELF, &u);
  return u.ru_maxrss;
}
bool candidate(const Z &x, const Z &power, const Z &stop, Z &a, Z &b) {
  Z prev = power, v = 0;
  mpz_mod(a.get_mpz_t(), x.get_mpz_t(), power.get_mpz_t());
  b = 1;
  while (a > stop) {
    Z q = prev / a;
    prev -= q * a;
    prev.swap(a);
    v -= q * b;
    v.swap(b);
  }
  if (b < 0) {
    a = -a;
    b = -b;
  }
  return b <= stop && gcd(b, a) == 1;
}
struct System {
  int n, k, m, r, h;
  vector<Row> eq;
  Vec piv, cols, free;
  Mat U;
  string name;
  explicit System(const string &name) : name(name) {
    ifstream f(name + ".sparse");
    assert(f >> n >> k);
    int count;
    while (f >> count) {
      Row v(count);
      for (auto &[i, z] : v) {
        assert(f >> i >> z);
        assert(0 <= i && i < n + k);
      }
      eq.emplace_back(std::move(v));
    }
    assert(f.eof());
    m = eq.size();
    cout << "input " << name << " " << m << " " << n << " " << k << " " << cpu()
         << " " << resident() << endl;
  }
  Vec variables;
  void gauge() {
    ifstream f(name + ".gauge");
    int a, b;
    assert(f >> a >> b);
    assert(a == n);
    Mat Q(b, n);
    for (int j = 0; j < n; j++) {
      int w;
      assert(f >> w);
      while (w--) {
        int i;
        Z x;
        assert(f >> i >> x);
        assert(0 <= i && i < b);
        Q[i][j] = reduce(x);
      }
    }
    Factor G(std::move(Q));
    variables = G.free;
    for (int i = n; i < n + k; i++)
      variables.push_back(i);
    cout << "gauge " << name << " " << b << " " << G.r << " "
         << variables.size() << " " << cpu() << " " << resident() << endl;
  }
  void factor() {
    gauge();
    Vec map(n + k, -1);
    for (int j = 0; j < int(variables.size()); j++)
      map[variables[j]] = j;
    Mat A(m, variables.size());
    for (int j = 0; j < m; j++)
      for (auto &[i, z] : eq[j])
        if (map[i] >= 0)
          A[j][map[i]] = reduce(z);
    Factor F(std::move(A));
    r = F.r;
    piv.assign(F.rows.begin(), F.rows.begin() + r);
    for (int i : F.cols)
      cols.push_back(variables[i]);
    for (int i : F.free)
      free.push_back(variables[i]);
    h = free.size();
    cout << "rank " << name << " " << r << " " << h << " quotient " << h - k
         << " " << cpu() << " " << resident() << endl;
    if (!h)
      return;
    // Keep the row-permuted square pivot system, preserving both triangles.
    F.A = select_cols(F.A.row(0, r), F.cols);
    F.rows = F.cols = series(r);
    F.free.clear();
    U = F.inverse();
    F.A.clear();
    cout << "inverse " << name << " " << r << " " << cpu() << " " << resident()
         << endl;
  }
  bool verify(const Block &x) {
    for (auto &v : eq) {
      Z sum = 0;
      for (auto &[i, z] : v)
        if (x[i] != 0)
          mpz_addmul(sum.get_mpz_t(), z.get_mpz_t(), x[i].get_mpz_t());
      if (sum != 0)
        return false;
    }
    return true;
  }
  bool decode(const Block &sol, int h0, const Z &power, Block &x) {
    Z stop = sqrt(Z(power / 2)), den = 1;
    Block a(r), b(r);
    for (int j = 0; j < r; j++) {
      if (!candidate(sol[j * h + h0], power, stop, a[j], b[j]))
        return false;
      den = lcm(den, b[j]);
      if (bits(den) > bits(power) * 4)
        return false;
    }
    x.assign(n + k, 0);
    x[free[h0]] = den;
    for (int j = 0; j < r; j++)
      if (a[j] != 0)
        x[cols[j]] = a[j] * (den / b[j]);
    return verify(x);
  }
  void solve() {
    if (!h)
      return;
    Vec cp(n + k, -1), fp(n + k, -1);
    for (int i = 0; i < r; i++)
      cp[cols[i]] = i;
    for (int i = 0; i < h; i++)
      fp[free[i]] = i;
    Block sol(r * h), b(r * h);
    for (int i = 0; i < r; i++)
      for (auto &[j, z] : eq[piv[i]])
        if (fp[j] >= 0)
          b[i * h + fp[j]] = -z;
    vector<Block> x(h);
    vector<bool> done(h);
    Z power = 1;
    int left = h;
    for (int step = 1; step <= 400; step++) {
      Mat B(r, h);
      for (int i = 0; i < r * h; i++)
        B.buf[i] = reduce(b[i]);
      auto d = mm(U, B);
      for (int i = 0; i < r; i++) {
        for (int k = 0; k < h; k++)
          if (d[i][k])
            sol[i * h + k] += power * int(d[i][k]);
        for (auto &[j, z] : eq[piv[i]])
          if (cp[j] >= 0) {
            auto row = d[cp[j]];
            for (int k = 0; k < h; k++) {
              auto p = b[i * h + k].get_mpz_t();
              if (row[k] > 0)
                mpz_submul_ui(p, z.get_mpz_t(), row[k]);
              else if (row[k] < 0)
                mpz_addmul_ui(p, z.get_mpz_t(), -row[k]);
            }
          }
        for (int k = 0; k < h; k++) {
          auto p = b[i * h + k].get_mpz_t();
          assert(mpz_divisible_ui_p(p, P));
          mpz_divexact_ui(p, p, P);
        }
      }
      power *= P;
      if (step % 4)
        continue;
      for (int i = 0; i < h; i++)
        if (!done[i] && decode(sol, i, power, x[i])) {
          done[i] = true;
          --left;
          cout << "lifted " << name << " " << i << " " << step << " "
               << bits(x[i][free[i]]) << " " << cpu() << " " << resident()
               << endl;
        }
      if (!left)
        break;
      if (step % 20 == 0)
        cout << "step " << step << " " << left << " " << cpu() << " "
             << resident() << endl;
    }
    assert(!left);
    ofstream f(name + ".ker");
    f << n << " " << k << " " << h << "\n";
    for (auto &v : x) {
      assert(verify(v));
      for (int i = 0; i < n + k; i++)
        f << v[i] << (i + 1 == n + k ? '\n' : ' ');
    }
    assert(f);
    cout << "verified " << name << " " << r << " " << h << " " << h - k << " "
         << cpu() << " " << resident() << endl;
  }
};
int main(int ac, char **av) {
  assert(ac > 2);
  P = atoi(av[1]);
  assert(P == 251 || P == 239);
  for (int j = 2; j < ac; j++) {
    System s(av[j]);
    s.factor();
    s.solve();
  }
}
