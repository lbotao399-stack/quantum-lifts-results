#pragma once
#include "products.cpp"
// Carry the marked scalar or the extra Taylor label through one spectator run
// at a time.
struct StreamCup : Cup {
  using Cup::Cup;
  static void accumulate(Panel &M, const Head &key, Mat A, int c) {
    if (!A.any() || !c)
      return;
    auto &Z = M[key];
    if (Z.m)
      Z.view().plus(A, c);
    else
      Z = scale(std::move(A), centre(c));
  }
  Mat transmit(const Shape &s, const Shape &r, int a, const Shape &w, View C) {
    assert(horizontal(s, r));
    const int aa = parent(a, odd);
    auto &m = L.rest(s, a, w), &n = R.rest(r, aa, w);
    assert(m.n == C.m);
    if (!m.n || !n.n || !C.any())
      return Mat(n.n, C.n);
    if (w.empty() || (max(n.n, m.n) <= 365 && len(w) <= 6))
      return mm(send(s, r, a, w), C);
    const auto x = w[0];
    Panel out;
    auto G = expand_edge(L, s, a, w, x, C);
    for (auto &[key, F] : G) {
      if (!F.any())
        continue;
      auto &[u, b, h] = key;
      for (auto &[next, sub] : n.ranges) {
        auto &[v, c, l] = next;
        if (parent(b, odd) != c || !horizontal(u, v))
          continue;
        int f = twist(a, b, h, l);
        if (!f)
          continue;
        f = centre(f * transport(s, r, v, u, -d, x));
        if (f)
          accumulate(out, next, transmit(u, v, b, w.substr(1), F), f);
      }
    }
    return fold_edge(R, r, aa, w, x, out, C.n);
  }
  static Mat pack(View input, Position a, View M = {}) {
    Mat X;
    if (M.m)
      X = mm(M, View{input[0], a.n, a.h * input.n, a.h * input.n});
    else
      X = Mat(View{input[0], a.n, a.h * input.n, a.h * input.n});
    Mat C(a.h, X.m * input.n);
    for (int j = 0; j < X.m; j++)
      C.col(input.n * j, input.n).assign(View{X[j], a.h, input.n, input.n});
    return C;
  }
  static void emit(View target, Position b, View C, int f = 1) {
    assert(C.m == b.h && C.n == b.n * target.n);
    for (int j = 0; j < b.n; j++)
      target.row(b.x + b.h * j, b.h)
          .plus(C.col(target.n * j, target.n), centre(f));
  }
  void run_panel(const Matrices &src, Matrices &dst) {
    for (auto &[w, X] : src) {
      if (!X.any())
        continue;
      if (getenv("DETAIL"))
        printf("cup %s %s width %d %.2f mem%zu\n", serial(R.t).c_str(),
               serial(w).c_str(), X.n, now(), active_bytes >> 20);
      for (auto &[key, a0] : L.layout(w).entry) {
        const auto &[s, a] = key;
        auto input = X.row(a0.x, a0.size());
        if (!input.any())
          continue;
        if (d > 1) {
          if (!dst.count(w))
            continue;
          for (auto &[out, b0] : R.layout(w).entry) {
            const auto &[q, b] = out;
            if (parent(a, odd) != b || !horizontal(s, q))
              continue;
            auto &M = pure(s, q, a);
            if (!M.any())
              continue;
            Mat Z = pack(input, a0, M);
            if (Z.any())
              emit(dst.at(w), b0, transmit(s, q, a, w, Z));
          }
          continue;
        }
        Shape v = add_one(w, 2);
        if (!s.empty() && dst.count(v)) {
          const auto &target = R.layout(v).entry;
          for (int i : corners(s)) {
            Shape l = drop(s, i);
            auto x = one(s, a, i);
            int weight = mod(ntab(l) * inv(ntab(s))) * degree(s);
            for (auto [b, h, r, n] : index1(l, a).choices) {
              auto it = target.find({l, b});
              if (it == target.end())
                continue;
              Mat V = pack(input, a0, x->E.row(r, n));
              if (!V.any())
                continue;
              Panel out;
              for (auto &[head, sub] : R.rest(l, b, v).ranges) {
                auto &[q, c, g] = head;
                if (c != a || h != g || !vertical(s, q))
                  continue;
                int f = split(l, q, 1, 1).at(s).second;
                if (f)
                  accumulate(out, head, transmit(s, q, a, w, V), f);
              }
              if (!out.empty())
                emit(dst.at(v), it->second, fold_edge(R, l, b, v, 2, out, V.n),
                     weight);
            }
          }
        }
        int prev = 0;
        for (int i : w)
          if (prev != i) {
            prev = i;
            Shape r = remove_one(w, i), u = add_one(r, i + 1);
            if (!dst.count(u))
              continue;
            auto &idx = R.layout(u).entry;
            auto target = idx.find(key);
            if (target == idx.end())
              continue;
            auto b0 = target->second;
            int z = sign(passed(w, i) * (i - 1) + passed(u, i + 1) * i) *
                    multiplicity(w, i);
            Mat V = pack(input, a0);
            Panel out;
            auto heads = expand_edge(L, s, a, w, i, V);
            for (auto &[head, g] : heads) {
              auto &[p, b, h] = head;
              if (!g.any())
                continue;
              for (auto &q : grow(s, R.t, i + 1)) {
                if (!vertical(p, q) || !R.rest(q, b, r).n)
                  continue;
                int f = split(s, q, i, 1).at(p).second;
                if (f)
                  accumulate(out, {q, b, h}, transmit(p, q, b, r, g), f);
              }
            }
            if (!out.empty())
              emit(dst.at(u), b0, fold_edge(R, s, a, u, i + 1, out, V.n), z);
          }
      }
      if ((active_bytes >> 20) > 1050) {
        spectator.clear();
        for (auto p : {&L, &R})
          for (auto &[q, m] : p->parts)
            m.tools.clear();
      }
    }
  }
};
