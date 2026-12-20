// Locate the historical dotted primary in the eight-dimensional outgoing frame.
#include "recipes.hpp"
#include "prefix.cpp"
#include "tail.cpp"
#include "differential.cpp"
#include "products.cpp"
#include "batch.hpp"

int main() {
  setvbuf(stdout, nullptr, _IOLBF, 0);
  read_tables("adjoint");
  readMetric();
  Paths p(decode("EBBBB"), 1);
  auto a = p.spaces(8), b = p.spaces(9), c = p.spaces(10);
  auto S = zeros(b, 1);
  for (const string &k : {"BBBB", "BBC", "CC"}) {
    Shape w = decode(k);
    source::literal(p, w, S.at(w), true);
  }
  Splits op(p);
  auto L = zeros(c, 1);
  for (auto &[w, x] : S)
    for (auto &v : targets(w))
      if (c.count(v))
        op.apply(w, v, x, L.at(v), false);
  assert(!gather(L).any());
  Wick radial(p);
  auto X = gather(S);
  auto W = radial.weight(b, X);
  Q norm = mm(tr(X), W)[0][0] / 216;
  cout << "dotted Wick " << norm << endl;
  assert(norm == 5171748864L);
  vector<Word> recipes;
  ifstream input("partners");
  string line;
  while (getline(input, line)) {
    istringstream in(line);
    Word w;
    string s;
    while (in >> s)
      w.push_back(decode(s));
    recipes.push_back(w);
  }
  assert(recipes.size() == 18);
  auto inputs = prescribed(p, 9, recipes);
  auto cross = mm(tr(inputs), W);
  auto adj = zeros(a, 1);
  auto Y = scatter(W, b);
  for (auto &[w, x] : adj)
    for (auto &v : targets(w))
      if (b.count(v))
        op.apply(w, v, Y.at(v), x, true);
  Mat R = gather(adj);
  ofstream out("partner.cross");
  out << norm << endl;
  for (auto &x : R.buf)
    out << x << endl;
  for (auto &x : cross.buf)
    out << x << endl;
  out.close();
  assert(out);
}
