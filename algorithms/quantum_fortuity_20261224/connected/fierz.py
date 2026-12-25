"""Compute each traceless colour factor by eliminating a pair at a time."""

from functools import lru_cache


def trace_cycles(w):
    seen = set()
    out = []
    for k in range(len(w)):
        if k in seen:
            continue
        row = []
        while k not in seen:
            row.append(k)
            seen.add(k)
            k = w[k]
        out.append(tuple(row))
    return tuple(out)


@lru_cache(maxsize=65000)
def reduce_colour(traces):
    if not traces:
        return 1
    if any(len(v) == 1 for v in traces):
        return 0
    if any(not v for v in traces):
        return 4 ** traces.count(()) * reduce_colour(tuple(v for v in traces if v))
    w = traces[0]
    a = w[0]
    if a in w[1:]:
        j = w.index(a, 1)
        u = w[1:j]
        v = w[j + 1 :]
        tail = traces[1:]
        return 4 * reduce_colour((u, v) + tail) - reduce_colour((u + v,) + tail)
    n = next(i for i, t in enumerate(traces) if i and a in t)
    z = traces[n]
    j = z.index(a)
    u = w[1:]
    v = z[j + 1 :] + z[:j]
    tail = traces[1:n] + traces[n + 1 :]
    return 4 * reduce_colour((u + v,) + tail) - reduce_colour((u, v) + tail)


def fierz(a, b):
    return reduce_colour(tuple(t[::-1] for t in trace_cycles(a)) + trace_cycles(b))
