// Every Pfaffian edge matching, with the native split and fixed linear tests.
// Signed int rows hold at most 945 matchings times 13 times 126 ordered splits.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <ctime>
#include <iostream>
#include <map>
#include <string>
#include <vector>
using namespace std;
using U = unsigned char;
using Word = basic_string<char>;
struct Shape {
  int s;
  vector<int> lengths;
  vector<int> ix;
};
struct Change {
  U a, b;
  int neg;
};
struct Letter {
  bool odd;
  vector<Change> splits;
} letter[200];
int p(unsigned int i) { return __builtin_popcount(i); }
void init() {
  for (int m = 1; m < 200; m++) {
    int i = m / 40, j = (m / 8) % 5, t = m % 8;
    letter[m].odd = !(p(t) & 1);
    for (int a = 0; a <= i; a++)
      for (int b = 0; b <= j; b++)
        for (int f = 0; f < 8; f++)
          if ((f & t) == f) {
            int k = a * 40 + b * 8 + f;
            if (k == 0 || k == m)
              continue;
            int g = t - f, z = p(t) + (p(f) + 1) * p(g);
            for (int h = 0; h < 3; h++)
              if ((f >> h) & 1)
                z += p(g & ((1 << h) - 1));
            letter[m].splits.push_back({U(k), U(m - k), z & 1});
          }
  }
}
int parity(const Word &v) {
  int d = 0;
  for (U i : v)
    d += letter[i].odd;
  return d;
}
bool norm(Word &t, int &z, bool comm) {
  int n = t.size(), d = parity(t);
  if (comm) {
    if (n % 2)
      return false;
    for (int i = 0; i < n; i++)
      if (letter[U(t[i])].odd)
        for (int j = 0; j < i; j++)
          if (letter[U(t[j])].odd) {
            if (t[i] == t[j])
              return false;
            z += U(t[i]) < U(t[j]);
          }
    sort(t.begin(), t.end());
  } else {
    Word y = t, x = t;
    int h = 0;
    for (int q = 0; q < 2; q++) {
      int r = 0;
      for (int j = 0; j < n; j++) {
        int b = (q * (n + d * (d - 1) / 2) + r * (d - r)) & 1;
        if (x < y) {
          y = x;
          h = b;
        } else if (x == y && h != b)
          return false;
        r += letter[U(x[0])].odd;
        rotate(x.begin(), x.begin() + 1, x.end());
      }
      reverse(x.begin(), x.end());
    }
    t = y;
    z += h;
  }
  return true;
}
int cross(const vector<Word> &v, const Shape &r, const vector<U> &a) {
  int d = 0;
  for (int i = 0; i < (int)a.size(); i++)
    if (letter[a[r.ix[i]]].odd)
      for (int j = 0; j < i; j++)
        if (letter[a[r.ix[j]]].odd)
          d += r.ix[j] > r.ix[i];
  return d;
}
int seed = 17;
void point(vector<Word> v, int z, int coeff, int *row, int len, bool comm) {
  int h = v.size(), o[10];
  assert(h < 10);
  for (int i = 0; i < h; i++) {
    Word &t = v[i];
    if (!norm(t, z, comm))
      return;
    o[i] = parity(t) & 1;
    if (o[i])
      for (int j = 0; j < i; j++)
        if (o[j]) {
          if (t == v[j])
            return;
          z += t < v[j];
        }
  }
  sort(v.begin(), v.end());
  uint64_t hash = seed;
  for (auto &t : v) {
    hash = hash * 251 + t.size();
    for (U l : t)
      hash = hash * 251 + l;
  }
  hash ^= hash >> 33;
  hash *= 0xff51afd7ed558ccdULL;
  hash ^= hash >> 33;
  row[(hash >> 1) % len] += ((z ^ hash) & 1) ? -coeff : coeff;
}
int main(int argc, char **argv) {
  assert(argc >= 2);
  if (argc >= 3)
    seed = stoi(argv[2]);
  const string mode = argv[1];
  init();
  int n, Y, N;
  cin >> n >> Y >> N;
  int countTypes;
  cin >> countTypes;
  vector<vector<Shape>> banks(countTypes);
  for (int k = 0; k < countTypes; k++) {
    int count;
    cin >> count;
    for (int i = 0; i < count; i++) {
      Shape r;
      int m;
      cin >> r.s >> m;
      r.lengths.resize(m);
      r.ix.resize(Y);
      for (int &x : r.lengths)
        cin >> x;
      for (int &x : r.ix)
        cin >> x;
      banks[k].push_back(r);
    }
  }
  int width = mode == "j" ? 700 : 440;
  for (int step = 0; step < N; step++) {
    int a, s;
    cin >> a >> s;
    assert(a >= 0 && a < countTypes);
    vector<U> x(Y);
    for (auto &c : x) {
      int m;
      cin >> m;
      assert(0 < m && m < 200);
      c = m;
    }
    assert(cin);
    vector<int> row(width);
    for (auto &r : banks[a]) {
      vector<Word> w;
      int cursor = 0;
      for (int l : r.lengths) {
        Word t;
        for (int i = 0; i < l; i++)
          t.push_back(x[r.ix[cursor++]]);
        w.emplace_back(t);
      }
      int z = cross(w, r, x);
      if (mode == "j")
        point(w, z, s * r.s, row.data() + 440, 260, true);
      if (mode == "c") {
        point(w, z, s * r.s, row.data(), width, true);
        continue;
      }
      if (mode == "i") {
        point(w, z, s * r.s, row.data(), width, false);
        continue;
      }
      for (auto &t : w) {
        for (int i = 0; i < (int)t.size(); i++) {
          U l = t[i];
          for (auto d : letter[l].splits) {
            t[i] = char(d.a);
            t.insert(i + 1, 1, char(d.b));
            point(w, z + d.neg, s * r.s, row.data(), 440, false);
            t.erase(i + 1, 1);
            t[i] = char(l);
          }
          z += letter[l].odd;
        }
      }
    }
    if (fwrite(row.data(), 4, width, stdout) != (size_t)width)
      return 1;
  }
}
