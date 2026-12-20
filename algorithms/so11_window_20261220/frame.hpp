#include "core.hpp"
bool detail = false, verify = false;
struct BasisF {
  Mat E, D;
  Vec free;
  int offset = 0;
};
#include "alternate.hpp"
struct Frame {
  Grade g;
  map<Signature, BasisF> f;
  int h = 0;
  State t;
  int p;
  Frame(State t, int p) : g(grade(t, p)), t(t), p(p) {
    for (auto &[q, w] : g) {
      auto &b = f[q];
      b.offset = h;
      int n = dim(w);
      if (p == 0) {
        b.free = series(n);
        h += n;
        continue;
      }
      auto v = shadow(t, w, 1), u = shadow(t, w, 2);
      double start = now();
      Mat B = assemble(t, w, u, 2);
      if (P == 239) {
        quotient_frame(t, w, v, std::move(B), b);
        h += b.free.size();
        continue;
      }
      Mat A = assemble(t, w, v, 1);
      double middle = now();
      Mat H(A.m + B.m, n);
      H.row(0, A.m).assign(A);
      H.row(A.m, B.m).assign(B);
      B.clear();
      Factor F(std::move(H));
      b.free = F.free;
      h += b.free.size();
      b.E = F.kernel();
      F.A.clear();
      if (!b.E.n)
        continue;
      auto x = assemble(t, v, w, 3);
      int c = -inv(2 * (12 + p));
      if (verify) {
        auto y = mm(x, A);
        assert(!mm(y, b.E).any());
        auto z = mm(y, x);
        z.view().plus(x, -2 * (12 + p));
        assert(!z.any());
      }
      b.D = scale(mm(select_rows(x, b.free), A), c);
      for (int i = 0; i < b.D.m; i++) {
        auto &r = b.D[i][b.free[i]];
        r = centre(r + 1);
      }
      if (verify)
        assert(mm(b.D, b.E).view().isId());
      if (detail && (n > 50 || now() - start > .1))
        printf(" frame %d %s %s %d %d %d -> %d %.3f %.3f rss %ld cache %.1f "
               "%.1f\n",
               p, serial(q.first).c_str(), serial(q.second).c_str(), n, dim(v),
               dim(u), b.E.n, middle - start, now() - start, resident(),
               toolBytes / 1e6, basisBytes / 1e6);
    }
  }
};
Mat d(Frame &a, Frame &b) {
  Mat H(b.h, a.h);
  for (auto &[q, x] : a.g) {
    auto &u = a.f.at(q);
    if (u.free.empty())
      continue;
    set<Signature> possible;
    for (auto &[w, e] : x)
      transitions(w, 0, [&](const Rule &r, const Shape &s) {
        possible.insert(packet(s));
      });
    for (auto &t : possible) {
      if (!b.g.count(t))
        continue;
      auto &v = b.f.at(t);
      if (v.free.empty())
        continue;
      double start = now();
      Mat A = assemble(a.t, x, b.g.at(t), 0);
      double mid = now();
      if (!A.any())
        continue;
      auto M = u.E.n ? mm(A, u.E) : std::move(A);
      Mat B = mm(v.D, M);
      if (verify) {
        auto l = shadow(b.t, b.g.at(t), 1);
        auto S = assemble(b.t, b.g.at(t), l, 1);
        auto U = assemble(b.t, l, b.g.at(t), 3);
        auto y = mm(v.E, B);
        y.view().plus(M, -1);
        if (P == 239) {
          Mat diff = mm(S, y);
          addmul(y, U, diff, -inv(2 * (12 + b.p)));
        } else
          addmul(y, U, mm(S, M), inv(2 * (12 + b.p)));
        assert(!y.any());
      }
      H.sub(v.offset, u.offset, B.m, B.n).assign(B);
      if (detail && now() - start > .05)
        printf(" d %d %s %s -> %s %s %d %d %.3f %.3f rss %ld cache %.1f %.1f\n",
               a.p, serial(q.first).c_str(), serial(q.second).c_str(),
               serial(t.first).c_str(), serial(t.second).c_str(), B.m, B.n,
               mid - start, now() - start, resident(), toolBytes / 1e6,
               basisBytes / 1e6);
    }
  }
  return H;
}
