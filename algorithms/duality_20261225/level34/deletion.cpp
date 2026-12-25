#include "slots.cpp"
#include <fstream>
#include <iostream>
#include <sstream>
Shape decode(string x) {
  for (auto &i : x)
    i -= 'A' - 1;
  return x;
}
Mat readM(const string &f) {
  ifstream s(f, ios::binary);
  int m, n;
  s.read((char *)&m, 4);
  s.read((char *)&n, 4);
  assert(s);
  Mat A(m, n);
  s.read((char *)A.buf.data(), A.size());
  assert(s);
  return A;
}
void writeM(const string &f, const Mat &M) {
  ofstream s(f, ios::binary);
  s.write((char *)&M.m, 4);
  s.write((char *)&M.n, 4);
  s.write((char *)M.buf.data(), M.size());
  assert(s);
}
struct Rec {
  int n;
  map<Shape, Mat> del;
  map<pair<Shape, int>, Mat> made;
};
map<Key, Rec> recs;
int main(int argc, char **argv) {
  assert(argc == 2);
  P = atoi(argv[1]);
  assert(P == 251 || P == 239);
  recs[{{}, 0}].n = 1;
  string row;
  ifstream in("l7");
  int tests = 0;
  long long total = 0;
  assert(in);
  while (getline(in, row)) {
    istringstream u(row);
    string tag;
    int y, p, m, n;
    u >> tag >> y >> p >> m >> n;
    if (!n)
      continue;
    auto t = decode(tag);
    string key = tag + "-" + to_string(y);
    auto &a = recs[{t, y}];
    a.n = n;
    auto A = readM("r7/" + key);
    assert(A.m == n && A.n == m);
    ifstream sel("pick/" + key);
    Vec piv;
    int v;
    while (sel >> v)
      piv.push_back(v);
    assert(n == piv.size());
    Mat M = mm(invert(select_cols(A, piv)), A);
    assert(select_cols(M, piv).view().isId());
    // M contains every redundant recipe in the coordinates of the independent
    // recipes selected on seven planes. Columns of D below act in that basis.
    int at = 0;
    ifstream edges("source/" + key);
    string label;
    int k, h;
    map<Shape, Mat> ans;
    for (auto &[key2, b] : recs) {
      auto &[w, z] = key2;
      if (z != y - 2 || degree(w) + 2 != degree(t) || !horizontal(w, t))
        continue;
      ans.emplace(w, Mat(b.n, m));
    }
    while (edges >> label >> k >> h) {
      auto s = decode(label);
      auto &b = recs.at({s, k});
      if (h == 3 || h < 0)
        break;
      assert((h == 1 || h % 2 == 0) && h == degree(t) - degree(s));
      a.made[{s, h}] = Mat(M.col(at, b.n));
      for (auto &[w, F] : ans) {
        auto &c = recs.at({w, y - 2});
        auto dest = F.col(at, b.n);
        // If the last factor survives, move the previously deleted
        // horizontal pair past it. The other term removes the new quadratic.
        if (h == 2 && w == s)
          dest.assign(eye(b.n));
        for (auto &[z, D] : b.del) {
          if (!horizontal(z, w) || !D.any())
            continue;
          int mult;
          {
            auto z1 = move_blocks(z, lift(z, s, t, false, false), 2, h);
            mult = coeff(z1, lift(z, w, t, false, false), false);
          }
          if (!mult)
            continue;
          if (z.empty()) {
            if (h == 1)
              continue;
            assert(len(w) == 1 && c.made.count({z, h}));
          }
          if (c.made.count({z, h}))
            addmul(dest, c.made.at({z, h}), D, mult);
          else {
            cerr << "failed " << serial(z) << " " << serial(w) << " "
                 << serial(t) << " " << h << endl;
            abort();
          }
        }
      }
      at += b.n;
    }
    if (len(t) == 1 && degree(t) == y) {
      assert(at + 1 == m);
      a.made[{{}, y}] = Mat(M.col(at, 1));
      if (y == 2)
        ans.at({})[0][at] = 1;
      at++;
    }
    for (auto i : piv)
      assert(i < at);
    for (auto &[w, F] : ans) {
      auto D = select_cols(F, piv);
      auto back = mm(D, M.col(0, at));
      back.view().plus(F.col(0, at), -1);
      if (back.any()) {
        cerr << "mismatch " << key << " " << serial(w) << " "
             << Factor(Mat(back)).r << " / " << n << " " << at << endl;
        return 1;
      }
      tests++;
      total += back.size();
      writeM("del/" + key + "-" + serial(w), D);
      a.del[w] = std::move(D);
    }
    flush_slots();
  }
  cout << "deletion " << P << " " << tests << " " << total << " " << now()
       << " " << resident() << endl;
}
