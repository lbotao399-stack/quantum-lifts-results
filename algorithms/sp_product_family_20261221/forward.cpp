// Direct verification of the registered family at Sp(5).
// The build script provides the signed Pfaffian and cyclic routines of
// paths.cpp.
#include "paths.cpp"
using Int = __int128;
struct Pair {
  int coeff, left, right;
};
static vector<Pair> rule[8][8];
static const w pure(2, char(1));
static V detector;
static Int total[3];
static long long retained[3];

int par(int x) { return 1 - (pc(x & 7) & 1); }
int oddword(const w &t) {
  int d = 0;
  for (int x : t)
    d += par(x);
  return d;
}

int standard(M &z) {
  int s = 1;
  for (size_t i = 0; i < z.size(); i++) {
    auto &t = z[i];
    int d = oddword(t);
    w best;
    int factor = 0;
    for (int b : {0, 1}) {
      w h = t;
      if (b)
        reverse(h.begin(), h.end());
      int y = sg(b * (t.size() + d * (d - 1) / 2));
      for (int j = 0; j < (int)h.size(); j++) {
        w a = h.substr(j) + h.substr(0, j);
        if (best.empty() || a < best)
          best = a, factor = y;
        else if (best == a && factor != y)
          factor = 0;
        y *= sg(par(h[j]) * (d - 1));
      }
    }
    if (!factor)
      return 0;
    t = best;
    s *= factor;
    if (d % 2)
      for (size_t j = 0; j < i; j++)
        if (oddword(z[j]) % 2) {
          if (z[j] == t)
            return 0;
          if (z[j] > t)
            s = -s;
        }
  }
  sort(z.begin(), z.end());
  return s;
}

void act(const M &t, ll count) {
  if (t.size() < 3)
    return; // detector has >= three traces after taking one derivative
  vector<int> l, start, end, owner, pref{0};
  int nplain = 0;
  for (auto &v : t) {
    int a = l.size();
    for (int x : v) {
      start.push_back(a);
      end.push_back(a + v.size());
      owner.push_back(&v - &t[0]);
      l.push_back(x);
      pref.push_back(pref.back() + par(x));
    }
    nplain += v == pure;
  }
  int L = l.size();
  assert(L == 14);
  for (int i = 0; i < L; i++)
    for (int j = i + 1; j < L; j++) {
      int u = l[i], v = l[j];
      if (rule[u][v].empty())
        continue;
      bool same = owner[i] == owner[j];
      int unchanged =
          nplain - int(t[owner[i]] == pure) - int(!same && t[owner[j]] == pure);
      if (!unchanged && !same)
        continue;
      int in = sg(par(u) * pref[i] + par(v) * (pref[j] - par(u)));
      M base;
      for (int h = 0; h < (int)t.size(); h++)
        if (h != owner[i] && h != owner[j]) {
          w a;
          for (int k = 0; k < L; k++)
            if (owner[k] == h)
              a += char(k);
          base.push_back(a);
        }
      auto interval = [](int a, int b) {
        w t;
        for (; a < b; a++)
          t += char(a);
        return t;
      };
      for (int x : {0, 1})
        for (int y : {0, 1}) {
          int a = i + x, b = j + y, phase = sg(x + y);
          auto test = [&](w p, w q, int sign, int empty) {
            if (p.size() == 1 || q.size() == 1 ||
                base.size() + int(!p.empty()) + int(!q.empty()) < 4)
              return;
            M rows = base;
            if (!p.empty())
              rows.push_back(p);
            if (!q.empty())
              rows.push_back(q);
            for (auto z : rule[u][v]) {
              l[i] = z.left;
              l[j] = z.right;
              M h;
              int flips = 0, oddbits = 0, planes = 0;
              for (auto &rr : rows) {
                w w1;
                for (int k : rr) {
                  if (par(l[k])) {
                    int r = k == i ? 0 : k == j ? 1 : k + 2;
                    flips += pc(oddbits >> (r + 1));
                    oddbits |= 1 << r;
                  }
                  w1 += char(l[k]);
                }
                if (w1 != pure || planes > 0)
                  h.push_back(w1);
                planes += w1 == pure;
              }
              l[i] = u;
              l[j] = v;
              if (!planes)
                continue;
              assert(planes >= unchanged && planes - unchanged <= 1);
              int m = standard(h);
              if (!m)
                continue;
              auto it = detector.find(key(h));
              if (it == detector.end())
                continue;
              Int c = Int(count) * phase * sign * z.coeff * in * sg(flips) * m *
                      it->second;
              total[0] += c * unchanged * (empty ? 8 : 1);
              total[1] += c * unchanged * (empty ? 2 : 0);
              total[2] += c * (planes - unchanged) * (empty ? 10 : 1);
              retained[0] += unchanged != 0;
              retained[1] += unchanged && empty;
              retained[2] += planes != unchanged;
            }
          };
          if (same) {
            w p = interval(a, b),
              q = interval(b, end[j]) + interval(start[i], a);
            test(p, q, 1, p.empty() || q.empty());
            reverse(p.begin(), p.end());
            test(q + p, {}, sg(p.size()), 0);
          } else {
            w p = interval(a, end[i]) + interval(start[i], a),
              q = interval(b, end[j]) + interval(start[j], b);
            test(p + q, {}, 1, 0);
            reverse(q.begin(), q.end());
            test(p + q, {}, -sg(q.size()), 0);
          }
        }
    }
}

M read_word(string a) {
  M m;
  for (char x : a)
    if (x == '.')
      m.emplace_back();
    else
      m.back() += char(x - '0');
  return m;
}

int main() {
  cin.exceptions(ios::failbit | ios::badbit);
  int n;
  cin >> n;
  for (int k = 0; k < n; k++) {
    int i, j, c, x, y;
    cin >> i >> j >> c >> x >> y;
    rule[i][j].push_back({c, x, y});
  }
  cin >> n;
  assert(n == 968);
  for (int k = 0; k < n; k++) {
    int g, c;
    cin >> g >> c;
    assert(1 <= g && g <= 6);
    M v;
    while (g--) {
      int t;
      cin >> t;
      assert(2 <= t && t <= 12);
      w h;
      while (t--) {
        int i;
        cin >> i;
        h += char(i);
      }
      v.push_back(h);
    }
    int s = standard(v);
    assert(s);
    assert(detector.emplace(key(v), c * s).second);
  }
  V a;
  cin >> n;
  assert(0 < n && n < 5000);
  map<M, ll> raised[2];
  ll mass = 0;
  for (int k = 0; k < n; k++) {
    ll c;
    string path;
    cin >> path >> c;
    M v = read_word(path);
    assert(v.size() == 7 && cin);
    int Y = 0, t[3] = {};
    for (auto &h : v)
      for (int m : h) {
        assert(m > 0 && m < 8);
        Y++;
        for (int j = 0; j < 3; j++)
          t[j] += m >> j & 1;
      }
    assert(Y == 14 && t[0] == 10 && t[1] == 3 && t[2] == 3);
    for (int j = 1; j < 3; j++)
      for (int b = 0; b < 7; b++)
        for (int l = 0; l < int(v[b].size()); l++) {
          int x = v[b][l];
          if ((x >> (j - 1) & 3) != 2)
            continue;
          M u = v;
          u[b][l] -= 1 << (j - 1);
          int s = normal(u[b], b == 0);
          s *= order(u, 1);
          inc(raised[j - 1], u, c * s);
        }
    mass += abs(c);
    expand(v, 6, c, a);
  }
  assert(mass && raised[0].empty() && raised[1].empty());
  strip(a);
  cout << "Pfaffian terms " << n << " words " << a.size() << endl;
  V d;
  for (auto &[t, c] : a)
    diff(decode(t), c, d);
  strip(d);
  cout << "classical derivative " << d.size() << endl;
  assert(d.empty());
  d.clear();
  d.rehash(0);
  for (auto &[t, c] : a) {
    auto z = decode(t);
    int s = 1;
    for (auto &v : z)
      for (int l : v)
        if (l == 7)
          s = -s;
    act(z, s * c);
  }
  for (int j = 0; j < 3; j++) {

    cout << j << " contacts " << retained[j] << " numerator " << ck(total[j])
         << endl;
  }
  assert(total[1] + total[2] == 0);
  if (n == 2832 && mass == 307811056) {
    assert(a.size() == 175156 && total[0] == 6 * 18247680);
    assert(total[1] == Int(6) * 1929416380);
  }
}
