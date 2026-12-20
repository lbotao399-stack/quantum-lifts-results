// Full compact highest multiplicities. No rows or derivative profiles are
// dropped.
#include "differential.cpp"
#include "prefix.cpp"
#include "products.cpp"
#include "recipes.hpp"
#include "tail.cpp"
using Table = map<Shape, int>;
Table starts(const Dims &d) {
  Table out;
  int k = 0;
  for (auto &[s, n] : d) {
    out[s] = k;
    k += n;
  }
  return out;
}
Mat whole(Splits &op, const Dims &a, const Dims &b) {
  Mat M(size_of(b), size_of(a));
  auto l = starts(a), r = starts(b);
  for (auto &[w, n] : a)
    for (auto &v : targets(w))
      if (b.count(v))
        pieces(op, w, v,
               [&](Position dst, Position src, const Q &f, View A, View B) {
                 int x = r[v] + dst.x, z = l[w] + src.x;
                 for (int i = 0; i < dst.n; i++)
                   for (int j = 0; j < src.n; j++) {
                     Q u = f * (A.m ? A[i][j] : Q(i == j));
                     if (!u)
                       continue;
                     M.sub(x + i * B.m, z + j * B.n, B.m, B.n).plus(B, u);
                   }
               });
  return M;
}

void writevec(ostream &o, const Vec &vec, int n) {
  for (int i = 0; i < n; i++)
    o << vec[i] << " ";
  o << "\n";
}
void build(string name, int y, int r, int n, int s, int h) {
  Paths p(decode(name), 1);
  auto a = p.spaces(y - 1), b = p.spaces(y), c = p.spaces(y + 1);
  assert(size_of(b) == n && h == n - r - s);
  Splits op(p);
  Wick wick(p);
  Mat Z(size_of(a) + size_of(c), n);
  {
    Mat B = whole(op, a, b);
    assert(prime::Factor(reduced(B)).r == r);
    Mat T = wick.weight(b, B);
    Z.row(0, T.n).assign(tr(T));
  }
  {
    Mat L = whole(op, b, c);
    assert(prime::Factor(reduced(L)).r == s);
    Z.row(size_of(a), L.m).assign(L);
  }
  prime::Factor F(reduced(Z));
  assert(F.r == n - h);
  ofstream o(name + ".system");
  o << Z.m << " " << Z.n << " " << r << " " << s << " " << h << "\n";
  writevec(o, F.rows, F.r);
  writevec(o, F.cols, F.r);
  writevec(o, F.free, h);
  long terms = 0;
  for (int i = 0; i < Z.m; i++) {
    for (int j = 0; j < n; j++)
      if (Z[i][j]) {
        o << j << " " << Z[i][j] << " ";
        terms++;
      }
    o << "\n";
  }
  o.close();
  assert(o);
  cout << name << " " << size_of(a) << " " << n << " " << size_of(c) << " " << r
       << " " << s << " " << h << " " << terms << " " << now() << " "
       << resident() << endl;
  flush_slots();
}
#ifndef FOR_MARKS
int main() {
  read_tables("adjoint");
  readMetric();
  int y, r, n, s, h;
  string name;
  while (cin >> name >> y >> r >> n >> s >> h)
    build(name, y, r, n, s, h);
  assert(cin.eof());
}
#endif
