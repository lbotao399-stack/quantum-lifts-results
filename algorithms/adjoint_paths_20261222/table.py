from racah import I, P, step, ident, kind, high, local, cache, np, layers
import sys, time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "su_windows_20261220"))
import characters as c

sys.modules["colour"] = sys.modules["adj"]


@cache
def ad(n, cycles):
    return c.chi(cycles, I), 0


c.ad = ad


def build(cap, dst):
    start = time.process_time()
    c.LIMIT[kind] = cap
    d = cap // 2
    dist = layers(d)
    nodes = sorted(dist, key=lambda x: (dist[x], x))
    labels = {v: i for i, v in enumerate(nodes)}

    def feasible(a, b, n):
        return a in dist and b in dist and dist[a] + dist[b] + n <= d

    edges = {
        a: sorted(
            [(b, i) for b, i in step(a) if feasible(a, b, 1)],
            key=lambda v: ((1 if P == 251 else -1) * labels[v[0]], v[1]),
        )
        for a in nodes
    }
    count = 0
    square = 0
    with dst.open("w") as out:

        def emit(*a):
            print(*a, file=out)

        emit(d, P, 0, 0, len(nodes))
        for i, a in enumerate(nodes):
            emit(i, dist[a], len(edges[a]))
            for b, j in edges[a]:
                w = len(high(a, b))
                assert w == len(high(b, a))
                emit(labels[b], j, w, *ident(w)[:, j])
        for a in nodes:
            for b in sorted(
                {b for v, j in edges[a] for b, h in edges[v] if feasible(a, b, 2)},
                key=labels.get,
            ):
                paths, T, B = local(a, b)
                q = [
                    paths.index((u, j, h))
                    for u, j in edges[a]
                    for v, h in edges[u]
                    if v == b
                ]
                assert sorted(q) == list(range(len(paths)))
                M = np.hstack([T[np.ix_(q, q)], B[q]])
                emit(labels[a], labels[b], len(paths), B.shape[1], *M.ravel())
                count += 1
                square += len(paths)
        emit(-1)
        print(
            kind,
            cap,
            P,
            len(nodes),
            count,
            square,
            "coupled",
            time.process_time() - start,
            flush=True,
        )
        shapes = list(c.diagrams(kind))
        emit(len(shapes))
        for t in shapes:
            n = sum(t)
            m = [
                c.sym(t, tuple(x + 1 for x in a)) if dist[a] <= min(n, d - n) else 0
                for a in nodes
            ]
            raw = c.cochains(kind, t)
            assert raw[-1][0] == m[0], (t, raw[-1], m[0])
            emit(len(t), *t, -1, *m, *(h for e in raw for h in e))
        print(
            kind, cap, P, len(shapes), "shapes", time.process_time() - start, flush=True
        )


if __name__ == "__main__":
    build(int(sys.argv[1]), Path(sys.argv[2]))
