#pragma once
#include "disk.hpp"
// Shift maps preserve each path-width packet. The cut may cross two packets.
struct Slice {
  int loc, offset, n, key;
};
struct Packet {
  map<Shape, vector<Slice>> v;
  map<int, Vec> blocks;
  void collect(const Words &w, const State &t) {
    for (auto &[a, d] : w) {
      trim();
      auto &keys = basis(a, t).group;
      assert((int)keys.size() == d.n);
      auto &q = v[a];
      for (int x = 0; x < d.n;) {
        int k = keys[x], y = x + 1;
        while (y < d.n && keys[y] == k)
          y++;
        auto &b = blocks[k];
        q.push_back({x, int(b.size()), y - x, k});
        while (x < y)
          b.push_back(d.x + x++);
      }
    }
  }
  int size(int key) const {
    return blocks.count(key) ? int(blocks.at(key).size()) : 0;
  }
};
struct Cut {
  const State t;
  Packet a, b;
  using Group = pair<int, int>;
  map<Group, Mat> out;
  int maxsize = 0;
  size_t attempted = 0, used = 0;
  Cut(const State &t, const Words &src, const Words &dst, int op) : t(t) {
    a.collect(src, t);
    b.collect(dst, t);
    for (auto &[w, x] : src) {
      map<Shape, vector<Rule>> m;
      transitions(w, op, [&](const Rule &r, const Shape &v) {
        if (dst.count(v))
          m[v].push_back(r);
      });
      for (auto &[v, rs] : m) {
        int n = dst.at(v).n;
        maxsize = max({maxsize, x.n, n});
        Mat A(n, x.n);
        for (auto &r : rs) {
          trim();
          step(A, w, t, r, v);
        }
        for (auto &u : a.v[w])
          for (auto &z : b.v[v]) {
            auto r = A.sub(z.loc, u.loc, z.n, u.n);
            if (!r.any())
              continue;
            assert(!op || u.key == z.key);
            auto &M = out.try_emplace(Group{z.key, u.key}, b.size(z.key),
                                      a.size(u.key))
                          .first->second;
            M.sub(z.offset, u.offset, z.n, u.n).assign(r);
          }
        attempted += A.size();
      }
    }
    for (auto &[k, M] : out)
      used += M.size();
  }
  Mat diag(int key) {
    auto it = out.find({key, key});
    if (it == out.end())
      return Mat(b.size(key), a.size(key));
    return std::move(it->second);
  }
};
struct Param {
  int n = 0, off = 0;
  Mat E, D;
  Vec idx;
};
struct Grid {
  State t;
  int p;
  Grade data;
  int n = 0;
  map<Signature, map<int, Param>> v;
  Grid(const State &t, int p) : t(t), p(p), data(grade(t, p)) {
    int peak = 0, maxraw = 0;
    size_t storage = 0;
    for (auto &[sig, w] : data) {
      auto start = now();
      if (p == 0) {
        Packet A;
        A.collect(w, t);
        for (auto &[i, vec] : A.blocks) {
          auto &r = v[sig][i];
          r.n = vec.size();
          r.off = n;
          r.idx = std::move(vec);
          n += r.n;
        }
        continue;
      }
      auto l = shadow(t, w, 1), g = shadow(t, w, 2);
      auto tm = now();
      Cut X(t, w, l, 1), Y(t, w, g, 2), Z(t, l, w, 3);
      unique_ptr<Cut> U;
      if (P == 239)
        U = make_unique<Cut>(t, l, shadow(t, l, 2), 2);
      auto after = now();
      maxraw = max(maxraw, X.maxsize);
      int high = 0;
      for (auto &[i, a] : X.a.blocks) {
        int d = a.size();
        high = max(d, high);
        peak = max(d, peak);
        auto &r = v[sig][i];
        r.idx = a;
        if (P == 239) {
          Mat B = Y.diag(i);
          Mat other = U->diag(i), lift = Z.diag(i);
          assert(other.n == lift.n && lift.m == B.n && B.n == d);
          {
            Vec free;
            Mat H = Factor(std::move(other)).kernel();
            Mat U = std::move(lift);
            Mat W = mm(U, H);
            H.clear();
            U.clear();
            assert(!mm(B, W).any());
            Factor G(tr(W));
            Vec pivot = G.cols, keep = G.free;
            Vec cols(G.rows.begin(), G.rows.begin() + G.r);
            G.A.clear();
            W = select_cols(W, cols);
            Factor F(select_cols(B, keep));
            Mat X = F.kernel();
            for (int j : F.free)
              free.push_back(keep[j]);
            int h = X.n;
            r.n = h;
            r.off = n;
            n += h;
            r.E = Mat(d, h);
            r.D = Mat(h, d);
            for (int i = 0; i < X.m; i++)
              copy_n(X[i], h, r.E[keep[i]]);
            if (!h)
              continue;
            Mat M = mm(select_rows(W, free), invert(select_rows(W, pivot)));
            for (int i = 0; i < h; i++) {
              r.D[i][free[i]] = 1;
              for (int j = 0; j < int(pivot.size()); j++)
                r.D[i][pivot[j]] = -M[i][j];
            }
            assert(!mm(B, r.E).any() && !mm(r.D, W).any() &&
                   mm(r.D, r.E).view().isId());
          }
        } else {
          Mat T = X.diag(i), O = Y.diag(i);
          if (T.n !=
              d) { // the moved vector can only affect implicit zero blocks
            assert(!T.any());
            T = Mat(T.m, d);
          }
          Mat J(T.m + O.m, d);
          J.row(0, T.m).assign(T);
          J.row(T.m, O.m).assign(O);
          O.clear();
          Factor F(std::move(J));
          r.n = F.free.size();
          r.off = n;
          n += r.n;
          if (!r.n)
            continue;
          r.E = F.kernel();
          F.A.clear();
          auto A = Z.diag(i);
          r.D = scale(mm(select_rows(A, F.free), T), -inv(2 * (10 + p)));
          for (int j = 0; j < r.n; j++)
            r.D[j][F.free[j]] = centre(r.D[j][F.free[j]] + 1);
          assert(mm(r.D, r.E).view().isId());
        }
        storage += r.E.size() + r.D.size();
      }
      if (getenv("DETAIL") && (dim(w) > 500 || now() - start > 1))
        cout << " part " << serial(sig.first) << "/" << serial(sig.second)
             << " " << dim(w) << " peak " << high << " blocks " << v[sig].size()
             << " times " << tm - start << " " << after - tm << " "
             << now() - after << " " << active_bytes / 1000000 << " "
             << resident() << endl;
    }
    cout << "grid " << serial(t.s) << " " << p << " " << n << " max " << peak
         << " element " << maxraw << " mem " << storage / 1000 << " "
         << active_bytes / 1000000 << " " << resident() << " " << now() << endl;
  }
};
