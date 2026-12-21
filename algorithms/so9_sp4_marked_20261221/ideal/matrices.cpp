#include "basis.cpp"
using Kernel = map<Step, int>;
Step readpath(const Shape &s, const Shape &path) {
  Step z{s};
  for (int i = 0; i < len(path); i += 2)
    z.push_back(finish(z.back(), path.substr(i, 2)));
  return z;
}
Kernel collect_colour(const Shape &s, const Bundle &v,
                      bool change_order = false) {
  Kernel a;
  for (auto &[t, q] : v) {
    auto add = [&](const Line &x) {
      for (auto &[p, k] : x)
        if (k) {
          auto z = readpath(s, p);
          int h = k;
          for (int i = 0; i + 1 < (int)z.size(); i++) {
            if (!sub(z[i], z[i + 1], sp)) {
              h = 0;
              break;
            }
            h = centre(h *
                       strip(z[i], z[i + 1], sp).at(p.substr(2 * i, 2)).second);
          }
          if (h)
            a[z] = centre(a[z] + h);
        }
    };
    if (change_order)
      add(reorder(s, q, {2, 3, 0, 1}));
    else
      add(q);
  }
  erase_if(a, [](auto &r) { return !r.second; });
  return a;
}
enum Mode { SPLIT, FIRST };
struct Part {
  Shape from, to;
  int nin, nout, kind, times;
};
vector<Part> work(Mode how, int diff, int y) {
  if (how == SPLIT) {
    if (diff == 1)
      return {{{2}, {}, 0, 2, 0, 1}};
    return {{{2, 2}, {2}, 0, 2, 0, 2}, {{3}, {2}, 0, 1, 0, -3}};
  }
  if (diff == 1)
    return {{{2}, {}, 1, 2, 0, y - 1}};
  return {{{2, 2}, {2}, 1, 2, 0, 2 * (y - 2)},
          {{2, 2}, {2}, 0, 1, 1, 1},
          {{3}, {2}, 1, 1, 2, y - 1}};
}
struct Fragment {
  Kernel a, b;
};
const Fragment &piece(const Step &p, Mode how, int both) {
  using Index = tuple<Step, int, int>;
  static map<Index, Fragment> memo;
  auto [it, added] = memo.try_emplace({p, how, both});
  auto &r = it->second;
  if (added) {
    auto &s = p.front();
    auto t = (how == SPLIT) ? insert(s, p, 0) : interact(s, p, 0);
    r.a = collect_colour(s, t);
    if (both)
      r.b = collect_colour(s, t, true);
  }
  return r;
}
// Project the ordered three-slot contraction onto the unique allowed tail.
int angular(const Step &p, const Step &q, Mode how, const Part &job,
            int surplus) {
  using Tag = tuple<Step, Step, int, int, int>;
  static map<Tag, int> memo;
  auto [it, fresh] = memo.try_emplace({p, q, how, job.kind, surplus});
  int &ans = it->second;
  if (!fresh)
    return ans;
  auto &s = p.front();
  assert(s == q.front());
  auto v = expand(joined(p, true));
  if (how == SPLIT)
    return ans = coeff(v, joined(q, true), false);
  auto &T = p.back(), &V = q.back();
  int h = degree(T) - degree(s) - 3;
  assert(0 <= h && h <= 2);
  if (h == 2)
    v = reorder(s, v, {3, 4, 0, 1, 2});
  if (surplus)
    v = swaprow(s, v, 0);
  Shape r = T;
  for (int i = 0; i < 3; i++)
    --r[i];
  assert(horizontal(r, V) && vertical(r, T));
  if (!inside(s, r))
    return ans = 0;
  Line out;
  for (auto &[a, k] : v)
    if (k) {
      auto w = a.substr(0, h);
      if (finish(s, w) != r)
        continue;
      int f = centre(k * strip(r, T, true).at(a.substr(h)).second);
      for (auto &[b, l] : strip(r, V, false))
        out[w + b] = centre(out[w + b] + f * l.first);
    }
  if (h == 2)
    out = reorder(s, out, {2, 3, 0, 1});
  if (h == 1)
    out = swaprow(s, out, 0);
  return ans = coeff(out, joined(q, true), false);
}
int triple_sign = 1;
void enter(Mat &M, int h, const Form &input, const Form &output, const Mat &D,
           const Mat &E, bool transpose) {
  if (!h)
    return;
  assert(output.mix.size() == 1 && output.mix.front().second == 1);
  int i = output.mix.front().first;
  Mat z;
  if (E.n)
    z = mm(D, E);
  auto &v = E.n ? z : D;
  assert(v.m == output.n && v.n == input.n);
  if (transpose) {
    auto q = tr(v);
    for (auto &[j, b] : input.mix)
      M.sub(j, i, input.n, output.n).plus(q, h * b);
  } else
    for (auto &[j, b] : input.mix)
      M.sub(i, j, output.n, input.n).plus(v, h * b);
}
Mat action(const Space &x, const Space &y, Mode how, bool transpose = false) {
  Mat M(transpose ? x.n : y.n, transpose ? y.n : x.n);
  assert(degree(x.t) - x.y == degree(y.t) - y.y + 1);
  for (auto &job : work(how, degree(x.t) - x.y, x.y)) {
    auto a = groupby(x, job.from, job.nin), b = groupby(y, job.to, job.nout);
    long long terms = 0;
    for (auto &[key, I] : a) {
      if (!b.count(key))
        continue;
      auto &O = b.at(key);
      map<Combo, Mat> basis;
      for (auto &[p, B] : I) {
        for (auto &[u, g] : B) {
          auto &raw = piece(u, how, job.kind);
          auto F = pulled(p, u, job.nin);
          for (auto &[q, C] : O) {
            int v = angular(p, q, how, job, 0);
            int w = job.kind == 2 ? angular(p, q, how, job, 1) : 0;
            if (!v && !w)
              continue;
            for (int k = 0; k <= (job.kind != 0); k++) {
              int f = v;
              if (job.kind == 1)
                f = centre(f * (k ? -8 : -4) * inv(3));
              if (job.kind == 2)
                f = centre(f * (k ? 2 : 1) * inv(3) + w * (k ? 1 : 2));
              f = centre(f * job.times * (job.kind == 2 ? triple_sign : 1));
              for (auto &[z, coef] : (k ? raw.b : raw.a)) {
                auto ix = C.find(z);
                if (ix == C.end())
                  continue;
                auto [pos, added] = basis.try_emplace({q, z});
                if (added)
                  pos->second = pushed(q, z, job.nout);
                enter(M, centre(coef * f), *g, *ix->second, pos->second, F,
                      transpose);
                terms++;
              }
            }
          }
        }
      }
    }
    cout << "terms " << serial(job.from) << " " << job.kind << " " << terms
         << " cpu " << now() << " rss " << resident() << endl;
  }
  return M;
}
