#include "variation.cpp"
int delta_coeff(const Step &before, const Step &after, Vec order) {
  static map<tuple<Step, Step, Vec>, int> memo;
  auto [it, fresh] = memo.try_emplace({before, after, order});
  if (fresh) {
    Line v;
    for (auto &[t, x] : join(before, true))
      v[t] = x.first;
    it->second =
        coeff(reorder(before.front(), v, order), join(after, false), false);
  }
  return it->second;
}
int fact(int r) { return r > 0 ? r * fact(r - 1) : 1; }
void act(Paths &L, Paths &R, const Matrices &src, Matrices &dst) {
  for (auto &[w, X] : src)
    for (auto &[old, pos] : L.layout(w).entry) {
      auto &[u, b] = old;
      View input = X.row(pos.x, pos.size());
      if (!input.any())
        continue;
      auto emit = [&](Shape s, int a, int end, Step before, Vec colors, View E,
                      Mat H, int r, Shape spec, int factor) {
        assert(before.back() == L.t);
        before.push_back(R.t);
        for (int i = 0; i <= r / 3; i++)
          for (int j = i; j <= (r - i) / 2; j++) {
            int l = r - i - j;
            Shape parts{char(i), char(j), char(l)};
            int weight = sign(i * j + i * l + j * l) * 2 * fact(r) /
                         (fact(i) * fact(j) * fact(l));
            if (i == l)
              weight = centre(weight * inv(6));
            else if (i == j || j == l)
              weight = centre(weight * inv(2));
            weight = centre(weight * factor);
            int singles = multiplicity(parts, 0);
            int n = degree(L.t) - degree(s);
            Vec order;
            int off = 0;
            Shape seq;
            for (int z = 0; z < 3; z++) {
              for (int h = 0; h < parts[z]; h++)
                order.push_back(off++);
              order.push_back(n + z);
              if (parts[z])
                seq += char(parts[z] + 1);
            }
            assert(off == r);
            while (off < n)
              order.push_back(off++);
            seq += spec;
            Shape tail = seq;
            sort(tail.begin(), tail.end());
            if (!dst.count(tail))
              continue;
            for (auto [p, q, c] : triples.at({a, end})) {
              Vec path{p, q, end};
              path.insert(path.end(), colors.begin(), colors.end());
              auto run = [&](auto &&self, Step after, int color, int depth,
                             Shape rem, Mat V, Mat W, int f,
                             Position target) -> void {
                auto z = after.back();
                if (depth < singles) {
                  int next = path[depth];
                  for (auto &v : grow(z, R.t, 1)) {
                    if (!dim(v, next))
                      continue;
                    Mat B(single(one(v, next, which(z, v)), z, color, next, 0));
                    if (V.n)
                      B = mm(B, V);
                    Step out = after;
                    out.push_back(v);
                    self(self, out, next, depth + 1, rem, B, W, f, target);
                  }
                  return;
                }
                if (depth == singles) {
                  auto &e = R.layout(tail).entry;
                  auto it = e.find({z, color});
                  if (it == e.end())
                    return;
                  target = it->second;
                }
                if (rem.empty()) {
                  assert(depth == int(path.size()) && z == R.t && color == 0);
                  int coeff = centre(f * delta_coeff(before, after, order));
                  if (!coeff)
                    return;
                  tensor_add(dst.at(tail).row(target.x, target.size()), input,
                             coeff, V, mm(W, H));
                  return;
                }
                int g = seq[depth - singles];
                for (auto &[out, D] : R.pull(z, color, rem, g)) {
                  auto &[v, col, idx] = out;
                  if (col != path[depth])
                    continue;
                  Step dest = after;
                  dest.push_back(v);
                  self(self, dest, col, depth + 1, remove_one(rem, g), V,
                       W.n ? mm(W, D.D) : D.D,
                       f * sign(passed(rem, g) * (g - 1)), target);
                }
              };
              run(run, {s}, a, 0, tail, E.n ? Mat(E) : Mat{}, Mat{},
                  centre(weight * c), {});
            }
          }
      };
      // Expose one letter of positive degree and retain the spectators in
      // order.
      auto act_on = [&](int r, int m, Shape s, int a, View E, Step z,
                        Shape rest) {
        auto expand = [&](auto &&self, Step states, Vec path, int now,
                          Shape rem, Mat H) -> void {
          if (rem.empty()) {
            int end = r == 1 ? b : path.front();
            if (r != 1)
              path.erase(path.begin());
            emit(s, a, end, states, path, E, H, r, rest, m);
            return;
          }
          int g = (!path.size() && r > 1) ? r : rem.front();
          for (auto &[head, G] : L.pull(states.back(), now, rem, g)) {
            auto &[v, c, k] = head;
            Vec newpath = path;
            newpath.push_back(c);
            Step out = states;
            out.push_back(v);
            self(self, out, newpath, c, remove_one(rem, g), mm(G.E, H));
          }
        };
        expand(expand, z, {}, b, w, eye(pos.h));
      };
      for (int k : corners(u)) {
        auto s = drop(u, k);
        int f = centre(centre(ntab(s) * inv(ntab(u))) * degree(u));
        auto o = one(u, b, k);
        for (auto [a, h, x, n] : index1(s, b).choices)
          act_on(1, f, s, a, o->E.row(x, n), {s, u}, w);
      }
      for (int r = 2; r <= degree(w); r++)
        if (multiplicity(w, r))
          act_on(r, sign(passed(w, r) * (r - 1)) * multiplicity(w, r), u, b, {},
                 {u}, remove_one(w, r));
    }
}
