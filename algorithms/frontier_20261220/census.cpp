#include "census.hpp"
#include <cstdlib>

static void head(Paths &p, int y, int n, int r, int h) {
  fprintf(result, "{\"t\":");
  show(result, p.t);
  fprintf(result, ",\"sign\":%d,\"Y\":%d,\"C\":%d,\"rank\":%d,\"H\":%d,",
          sign(p.goal), y, n, r, h);
}
static void finish(int stable, int generated) {
  fprintf(result, "\"stable\":%d,\"generated\":%d}\n", stable, generated);
}
void primary(Paths &p) {
  int d = degree(p.t);
  Splits op(p);
  Filter old;
  for (int y = 0; y <= d; y++) {
    if (!y) {
      int n = size_of(p.spaces(0));
      head(p, 0, n, 0, n);
      finish(n, 0);
      continue;
    }
    // For SU(3) the last split surjects when the scalar quotient
    // vanishes. Use this only when no kernel class has to be saved.
    if (fold && y == d - 1 && info.at(p.t).terminal == 0) {
      int n = size_of(p.spaces(y)), m = size_of(p.spaces(d));
      assert(n >= old.rank + m);
      if (n == old.rank + m) {
        head(p, y, n, m, 0);
        finish(0, 0);
        head(p, d, m, 0, 0);
        finish(0, 0);
        break;
      }
    }
    Filter current(op, y, old.pivots);
    int h = current.free.size(), n = size_of(current.domain);
    assert(h == n - old.rank - current.rank);
    head(p, y, n, current.rank, h);
    printf("%d ", h);
    if (h) {
      assert(y > 1);
      Matrices R = current.right(), L = old.left(current.free);
      assert(evaluate(L, R).view().isId());
      closed(op, R, current.image);
      closed(op, L, old.domain, true);
      Generated q(p, y, current.domain, h, &L, &R, nullptr);
      closed(op, q.data.X, current.image);
      q.data.save(p, y);
      fputc(',', result);
      finish(q.data.stable, q.data.generated);
      if (q.data.stable < h)
        printf("(S%d,P%d) ", q.data.stable, q.data.generated);
    } else
      finish(0, 0);
    op.prune(y);
    current.thin();
    old = std::move(current);
  }
}
void alternate(Paths &p) {
  int d = degree(p.t);
  Splits op(p);
  Dims current = p.spaces(0);
  Mat incoming(size_of(current), 0);
  int prev = 0;
  for (int y = 0; y <= d; y++) {
    Dims next = p.spaces(y + 1);
    Mat M = dense(op, current, next);
    assert(!mm(M, incoming).any());
    int n = M.n;
    int rank = Factor(tr(M)).r;
    int h = n - rank - prev;
    assert(h >= 0);
    head(p, y, n, rank, h);
    if (!y)
      finish(h, 0);
    else if (!h)
      finish(0, 0);
    else {
      Generated q(p, y, current, h, nullptr, nullptr, &incoming);
      if (q.data.all)
        assert(!mm(M, gather(q.data.X)).any());
      q.data.save(p, y);
      fputc(',', result);
      finish(q.data.stable, q.data.generated);
      if (q.data.stable < h)
        printf("(S%d,H%d) ", q.data.stable, h);
    }
    op.prune(y);
    current = std::move(next);
    incoming = std::move(M);
    prev = rank;
  }
}
int main(int argc, char **argv) {
  assert(argc >= 4);
  setvbuf(stdout, nullptr, _IOLBF, 0);
  read_tables(argv[1]);
  bool alt = string(argv[2]) == "dense";
  assert(alt || string(argv[2]) == "filtered");
  result = fopen(argv[3], "w");
  assert(result);
  verbose = getenv("TIMINGS") != nullptr;
  frame_cap = (unitary ? 192ull : 16ull) << 20;
  int done = 0;
  for (auto &t : diagrams) {
    if (argc > 4) {
      bool ok = false;
      for (int i = 4; i < argc; i++) {
        Shape u = argv[i];
        for (auto &x : u)
          x -= 'A' - 1;
        if (inside(t, u))
          ok = true;
      }
      if (!ok)
        continue;
    }
    for (int b = 0; b <= fold; b++) {
      double start = now();
      printf("%s %d ", serial(t).c_str(), b);
      {
        Paths p(t, b);
        if (alt)
          alternate(p);
        else
          primary(p);
      }
      flush_slots();
      printf("cpu %.3f total %.3f memory %ld\n", now() - start, now(),
             resident());
    }
    ++done;
  }
  assert(fclose(result) == 0);
  printf("PASS %d diagrams prime %d in %.3f CPU seconds, %ld bytes\n", done, P,
         now(), resident());
}
