#define FOR_MARKS
#include "states.cpp"

// The single marked Taylor slot is carried to the right. The unmarked
// prefixes of the two tableaux must agree. No colour slot moves.
using Boundary = map<tuple<Shape, Shape, Shape>, Q>;
struct Mark {
  Paths &left, &right;
  const Boundary &last;
  bool identity, other;
  map<tuple<Shape, Shape, Shape, int, Shape, int>, Mat> memo;
  const Mat &recurse(Shape u, Shape v, Shape s, int a, Shape w, int chosen) {
    // chosen>0: mark a letter still in w. Otherwise u,v extend s by the mark.
    auto [it, added] = memo.try_emplace({u, v, s, a, w, chosen});
    Mat &out = it->second;
    if (!added)
      return out;
    auto &l = left.rest(u, a, w), &r = right.rest(v, a, w);
    assert(l.n && r.n);
    if (w.empty()) {
      assert(!chosen && l.n == 1 && r.n == 1 && degree(u) == degree(s) + 1);
      out = Mat(1, 1);
      if (identity) {
        if (u == v)
          out[0][0] = lastnorm(s, which(s, u));
      } else {
        auto q = last.find({u, v, s});
        if (q != last.end())
          out[0][0] = q->second;
      }
      return out;
    }
    Mat G(l.E.m ? l.E.m : l.n, r.E.m ? r.E.m : r.n);
    int k = w[0];
    auto rem = w.substr(1);
    for (auto &[i, A] : l.ranges)
      for (auto &[j, B] : r.ranges) {
        auto &[x, b, h] = i;
        auto &[y, c, g] = j;
        if (b != c)
          continue;
        const Q &f = metric.at({a, b})[h][g];
        if (!f)
          continue;
        auto block = G.sub(A.x, B.x, A.n, B.n);
        if (chosen) {
          assert(u == s && v == s);
          if (k != chosen || (other && rem.find(k) != string::npos)) {
            if (x == y)
              block.plus(recurse(x, y, x, b, rem, chosen), f * blocknorm(s, x));
          } else {
            auto &bl = split(s, x, k - 1, 1), &br = split(s, y, k - 1, 1);
            for (auto &[p, z] : bl)
              if (br.count(p))
                block.plus(recurse(x, y, p, b, rem, 0),
                           f * z.first * br.at(p).first * blocknorm(s, p));
          }
        } else {
          for (auto &p : grow(s, x, k))
            if (vertical(p, x) && vertical(p, y)) {
              Q z = f * exchange(s, u, x, p, 1, k) * exchange(s, v, y, p, 1, k);
              if (z)
                block.plus(recurse(x, y, p, b, rem, 0), z * blocknorm(s, p));
            }
        }
      }
    if (l.E.n)
      G = mm(tr(l.E), G);
    if (r.E.n)
      G = mm(G, r.E);
    assert(G.m == l.n && G.n == r.n);
    return out = std::move(G);
  }
};

Q prefactor(Shape s, Shape w) {
  Q z = 1;
  for (int i = 1; i <= degree(s); i++)
    z *= i;
  z /= ntab(s);
  for (int i = 0; i < len(w); i++) {
    int k = w[i];
    z *= k * (1 + count(w.begin(), w.begin() + i, k));
    for (int j = 1; j < k; j++)
      z *= j * j;
  }
  return z;
}

int main(int argc, char **argv) {
  assert(argc == 2 || argc == 3);
  bool other = argc == 3;
  int s = atoi(argv[1]), y = 9 - s;
  assert(s == 0 || s == 2 || s == 4);
  read_tables("adjoint");
  readMetric();
  map<Shape, Q> weight;
  Boundary last;
  ifstream file("mark" + to_string(s));
  int a, b;
  assert(file >> a >> b);
  for (int i = 0; i < a; i++) {
    string x;
    Q c;
    assert(file >> x >> c);
    weight[decode(x)] = c;
  }
  for (int i = 0; i < b; i++) {
    string x, y, z;
    Q c;
    assert(file >> x >> y >> z >> c);
    last[{decode(x), decode(y), decode(z)}] = c;
  }
  string x;
  int m, r, n, k, h;
  vector<Shape> types;
  while (cin >> x >> m >> r >> n >> k >> h)
    if (m == y && h)
      types.push_back(decode(x));
  assert(!types.empty());
  ofstream out((other ? "other" : "pairs") + to_string(s));
  long blocks = 0, terms = 0;
  for (auto &t : types)
    for (auto &u : types) {
      if (other ? t < u : t > u)
        continue;
      if (t != u && none_of(last.begin(), last.end(), [&](auto &e) {
            return get<0>(e.first) == t && get<1>(e.first) == u &&
                   e.second != 0;
          }))
        continue;
      Paths p(t, 1), q(u, 1);
      Wick wick(p);
      Mark slot{p, q, last, false, other}, check{p, q, last, true, other};
      auto lhs = p.spaces(y), rhs = q.spaces(y);
      auto ia = starts(lhs), ib = starts(rhs);
      out << "T " << serial(t) << " " << serial(u) << "\n";
      for (auto &[w, n] : lhs)
        if (rhs.count(w)) {
          auto &Lp = p.layout(w).entry, &Lq = q.layout(w).entry;
          for (auto &[key, A] : Lp)
            if (Lq.count(key)) {
              auto B = Lq.at(key);
              auto &[e, c] = key;
              Mat empty(A.h, B.h);
              auto &plain = t == u ? wick.tailnorm(e, c, w) : empty;
              Mat scaleG = scale(Mat(plain), weight.at(t)), P(A.h, B.h),
                  R(A.h, B.h);
              for (int i = 0; i < len(w); i++) {
                int d = w[i];
                if (i && d == w[i - 1])
                  continue;
                int count = multiplicity(w, d);
                auto &identity = check.recurse(e, e, e, c, w, d);
                assert(identity.buf == plain.buf);
                Q J = Q(d - 1) / 2, J2 = J * J;
                auto &dots = slot.recurse(e, e, e, c, w, d);
                P.view().plus(scaleG, J2 * count * (d + 1) / 2);
                P.view().plus(dots, J2 * count * d / 2);
                R.view().plus(scaleG, J2 * J2 * count * (3 - d) / 2);
                R.view().plus(dots, J2 * J2 * count * d / 2);
              }
              auto &C = singlenorm(e, c);
              Q z = prefactor(e, w);
              assert(A.n == B.n && A.n == C.m && C.n == C.m);
              int l = ia.at(w) + A.x, r = ib.at(w) + B.x;
              if (!scaleG.any() && !P.any() && !R.any())
                continue;
              out << "B " << serial(w) << " " << l << " " << r << " " << C.m
                  << " " << A.h << " " << B.h << " " << z << "\n";
              for (const Mat *M : vector<const Mat *>{&C, &scaleG, &P, &R}) {
                for (int i = 0; i < M->m; i++)
                  for (int j = 0; j < M->n; j++)
                    if ((*M)[i][j]) {
                      out << i * M->n + j << " " << (*M)[i][j] << " ";
                      terms++;
                    }
                out << "\n";
              }
              blocks++;
            }
        }
      flush_slots();
      cout << serial(t) << " " << serial(u) << " " << blocks << " " << terms
           << " " << now() << " " << resident() << endl;
    }
  out.close();
  assert(out);
}
