#include "cut.hpp"
#include "repack.hpp"

static void store_columns(const string &name, const Matrices &z) {
  ofstream out(name);
  for (const auto &[w, m] : z) {
    out << serial(w) << " " << m.m << " " << m.n << "\n";
    for (int i = 0; i < m.m; i++)
      for (int j = 0; j < m.n; j++)
        out << int(m[i][j]) << (j + 1 == m.n ? '\n' : ' ');
  }
  out.close();
  assert(out);
}
[[maybe_unused]] static Matrices read_columns(const string &name,
                                              const Dims &dims, int n) {
  ifstream in(name);
  auto z = zeros(dims, n);
  for (auto &[w, m] : z) {
    string label;
    int a, b;
    assert(in >> label >> a >> b && label == serial(w) && a == m.m && b == m.n);
    for (auto &v : m.buf) {
      int u;
      assert(in >> u && u == centre(u));
      v = centre(u);
    }
  }
  string trailing;
  assert(!(in >> trailing) && in.eof());
  return z;
}

// The new columns have all packets in their support. Carry their
// coefficients through each cut alongside the active source packets.
static Matrices full(Splits &op, int y, Mask &old, const Matrices &extra,
                     int expected, int free0, bool dual) {
  auto &p = op.paths;
  auto lo = p.spaces(y), hi = p.spaces(y + 1);
  map<Shape, set<Shape>> links;
  Mask pending;
  Matrices X;
  int incoming = 0, rank = 0;
  const int n = extra.begin()->second.n;
  int k = n;
  Mat R = eye(n);
  vector<SavedCut> stack;
  for (auto &[w, m] : lo) {
    incoming += old[w].size();
    pending[w] = complement(m, old[w]);
    for (auto &l : targets(w))
      if (hi.count(l))
        links[w].insert(l);
  }
  vector<Shape> order;
  for (auto &[l, m] : hi)
    order.push_back(l);
  sort(order.begin(), order.end(), later);
  for (auto &l : order) {
    const int m = hi[l];
    int h = k;
    Shape w = add_one(l, 2);
    Vec chosen;
    if (pending.count(w)) {
      assert(links[w].count(l));
      chosen = std::move(pending.at(w));
      pending.erase(w);
    }
    Mask fresh;
    for (auto &[a, v] : pending)
      if (links[a].count(l)) {
        fresh.emplace(a, std::move(v));
        h += fresh[a].size();
      }
    Mat B(m, h);
    if (k) {
      Mat Y = mm(extra.at(l), R);
      for (auto &[a, J] : X)
        if (links[a].count(l))
          op.apply(a, l, J, Y, false);
      B.col(0, k).assign(Y);
    }
    int offset = k;
    for (auto &[a, v] : fresh) {
      pending.erase(a);
      Vec col(lo[a], -1);
      for (int j : v)
        col[j] = offset++;
      op.insert(a, l, col, B);
    }
    assert(offset == h);
    if (dual) {
      stack.emplace_back(l, w, X, R, chosen, fresh, m);
      recording = &stack.back();
    }
    Cut cut(op, w, l, chosen, std::move(B), true);
    recording = nullptr;
    printf("section %s dim %d shared %d pure %d remaining %d %.3f mem%zu\n",
           serial(l).c_str(), m, h, int(chosen.size()), cut.free, now(),
           active_bytes >> 20);
    rank += cut.piv.size();
    for (auto &[a, Z] : links)
      Z.erase(l);
    auto advance = [&](Mat &M) {
      Mat next(M.m, cut.free);
      if (k && cut.K.n)
        addmul(next.col(0, cut.K.n), M, cut.K.row(0, k));
      M = std::move(next);
    };
    advance(R);
    for (auto &[a, A] : X)
      advance(A);
    offset = k;
    for (auto &[a, v] : fresh) {
      int r = v.size();

      X[a] = Mat(lo[a], cut.free);
      addcolumn(X[a], cut.K.row(offset, r), v, 0);
      offset += r;
    }
    if (!chosen.empty()) {
      X[w] = Mat(lo.at(w), cut.free);
      addcolumn(X[w], cut.V, chosen, 0);
    }
    k = cut.free;
    for (auto it = p.parts.begin(); it != p.parts.end();) {
      auto &a = get<2>(it->first);
      if (links.count(a) && links[a].empty())
        it = p.parts.erase(it);
      else {
        if (a == l)
          it->second.tools.clear();
        ++it;
      }
    }
  }
  for (auto &[w, z] : pending)
    assert(z.empty());
  printf("ranks %d + %d => %d free %d auxiliary %d\n", incoming, rank,
         size_of(lo), k, n);
  for (auto &[a, m] : lo)
    if (!X.count(a))
      X[a] = Mat(m, k);
  assert(int(X.size()) == int(lo.size()));
  for (auto &[l, m] : hi) {
    Mat Y = mm(extra.at(l), R);
    for (auto &[w, a] : X) {
      auto all = targets(w);
      if (find(all.begin(), all.end(), l) != all.end())
        op.apply(w, l, a, Y, false);
    }
    assert(!Y.any());
  }
  printf("recheck %d original equations, exact in field\n", size_of(hi));

  assert(rank + incoming + k == size_of(lo) + n);

  assert(rank == expected && k == free0);
  assert(!R.any());
  if (!dual)
    return X;
  return extract(op, stack, y, extra, eye(n));
}

struct Base {
  int s, y;
  Shape t;
  Matrices x, l;
  Base(string label, int b, int m) : s(b), y(m), t(label) {
    for (auto &c : t)
      c -= 64;
    printf("target %s %d %d\n", label.c_str(), s, y);
    Paths p(t, s);
    Splits op(p);
    Mask past;
    for (int j = 0; j < y - 1; ++j) {
      Filter f(op, j, past);
      past = std::move(f.pivots);
      op.prune(j + 1);
    }
    Filter inc(op, y - 1, past);
    inc.thin();
    int out, h;
    Labels labels;
    {
      Filter f(op, y, inc.pivots);
      out = f.rank;
      h = int(f.free.size());
      x = f.right();
      labels = std::move(f.free);
      closed(op, x, f.image);
    }
    printf("solution %s %d %d %d %d %d %d %d\n", label.c_str(), s, y,
           size_of(inc.image), inc.rank, out, h, int(inc.free.size()));
    l = inc.left(labels);
    closed(op, l, inc.domain, true);
    assert(evaluate(l, x).view().isId());
  }
};
// Keep the small parent spaces in the original suffix frames.
// The three large diagrams use grouped suffixes for both kernel solves.
static Shape rows(string name) {
  for (auto &c : name)
    c -= 64;
  return name;
}
static Matrices product(string name, const Shape &parent, int k,
                        const Matrices &x) {
  Paths src(parent, k == 3 ? 0 : 1), dst(rows(name), 1);
  assert(degree(dst.t) - degree(src.t) == k && horizontal(src.t, dst.t));
  auto z = zeros(dst.spaces(13), x.begin()->second.n);
  multiply(src, dst, k == 1 ? 13 : 13 - k, k, 0, x, z);
  Splits op(dst);
  closed(op, z, dst.spaces(14));
  return z;
}
static Matrices from(string name, const Base &parent) {
  int k = degree(rows(name)) - degree(parent.t);
  assert((k == 2 || k == 3) && k + parent.y == 13 && parent.s == (k == 2));
  return product(name, parent.t, k, parent.x);
}
static Matrices convert(Paths &p, const Matrices &z) {
  Paths q(p.t, 1);
  auto x = Repack{q, p, {}}.convert(z);
  Splits op(p);
  closed(op, x, p.spaces(14));
  return x;
}
static Mask previous(Splits &op, int last) {
  Mask m;
  for (int y = 0; y <= last; y++) {
    Flow f(op, y, m);
    m = std::move(f.piv);
    printf("previous %s %d %d %d\n", serial(op.paths.t).c_str(), y, f.rank,
           f.k);
    op.prune(y + 1);
    op.doubles.clear();
  }
  return m;
}
static Matrices certify(string name, const Matrices &input, int inc,
                        int free0) {
  Paths p(rows(name), 1);
  p.factor_runs = true;
  Splits op(p);
  auto x = convert(p, input);
  auto past = previous(op, 11);
  int n = x.begin()->second.n;
  auto l = full(op, 12, past, x, inc + n, free0, true);
  closed(op, l, p.spaces(12), true);
  assert(evaluate(l, x).view().isId());
  printf("identity %s cosets %d checked boundary columns %d\n", name.c_str(), n,
         size_of(p.spaces(12)));
  return l;
}
static void show(const char *name, const Mat &a) {
  printf("%s", name);
  for (auto v : a.buf)
    printf(" %d", int(v));
  puts("");
}
static void hff() {
  Base f("FFF", 1, 11), v("FFE", 1, 11), e("FFE", 0, 10);
  auto r = from("HFF", f);
  Paths h(rows("HFF"), 1);
  h.factor_runs = true;
  auto q = from("HFF", e);
  auto a = scatter(gather(q).col(0, 1), Paths(h.t, 1).spaces(13));
  auto l = certify("HFF", a, 26047, 2);
  auto u = evaluate(l, convert(h, r));
  auto t = zeros(Paths(f.t, 1).spaces(11), 1);
  Paths input(v.t, 1), output(f.t, 1);
  multiply(input, output, 11, 1, 0, v.x, t);
  Splits op(output);
  closed(op, t, output.spaces(12));
  auto b = evaluate(f.l, t);
  show("FFE to FFF", b);
  show("FFF to HFF", u);
  auto v0 = mm(u, b);
  assert(v0.any());
  show("stable route", v0);
}
static Matrices hgf() {
  Base g("GFE", 0, 10), f("GFF", 1, 11);
  auto a = from("HGF", g), b = from("HGF", f);
  Paths low(rows("HGF"), 1);
  auto x = scatter(hcat(gather(a), gather(b).col(0, 1)), low.spaces(13));
  Splits check(low);
  closed(check, x, low.spaces(14));
  auto l = certify("HGF", x, 42283, 1);
  Paths p(low.t, 1);
  p.factor_runs = true;
  show("other quadratic", evaluate(l, convert(p, b)));
  return x;
}
static void hgg(const Matrices &v) {
  Paths p(rows("HGG"), 1);
  p.factor_runs = true;
  Splits op(p);
  auto past = previous(op, 11);
  Flow f(op, 12, past);
  assert(f.rank == 23977 && f.k == 0);
  op.prune(13);
  op.doubles.clear();
  auto x = full(op, 13, f.piv, zeros(p.spaces(14), 0), 50986, 4, false);
  closed(op, x, p.spaces(14));
  op.doubles.clear();
  auto l = full(op, 12, past, x, 23977 + 4, 0, true);
  assert(evaluate(l, x).view().isId());
  closed(op, l, p.spaces(12), true);
  Base h("HGE", 1, 11), g("GGF", 1, 11);
  auto T = convert(p, product("HGG", rows("HGF"), 1, v));
  auto H = convert(p, from("HGG", h));
  auto G = convert(p, from("HGG", g));
  auto M = hcat(hcat(evaluate(l, T), evaluate(l, H)), evaluate(l, G));
  assert(M.m == 4 && M.n == 7);
  show("images", M);
  for (int j = 0; j < 7; j++)
    assert(Factor(Mat(M.col(0, j + 1))).r == 1 + (j >= 2) + (j >= 6));
  Mat E = eye(4);
  Mat A = hcat(hcat(M.col(0, 1), M.col(2, 1)), hcat(M.col(6, 1), E.col(0, 1)));
  Mat B = invert(A);
  show("last dual", Mat(B.row(3, 1)));
  auto z = scatter(hcat(hcat(gather(T).col(0, 1), gather(T).col(2, 1)),
                        hcat(gather(G), gather(x).col(0, 1))),
                   p.spaces(13));
  auto d = scatter(mm(gather(l), tr(B)), p.spaces(13));
  assert(evaluate(d, z).view().isId());
  closed(op, z, p.spaces(14));
  closed(op, d, p.spaces(12), true);
  auto check = hcat(hcat(evaluate(d, T), evaluate(d, H)), evaluate(d, G));
  assert(!check.row(3, 1).any());
  printf("HGG cycles %d dual %d products %d boundary columns %d\n",
         size_of(p.spaces(13)), B.n, M.n, size_of(p.spaces(12)));
  store_columns("HGG.cycles", z);
  store_columns("HGG.dual", d);
}
int main(int argc, char **argv) {
  assert(argc == 2);
  read_tables(argv[1]);
  frame_cap = 110ull << 20;
  setvbuf(stdout, nullptr, _IOLBF, 0);
  hff();
  hgg(hgf());
  return 0;
}
