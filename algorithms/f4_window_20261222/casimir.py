from pathlib import Path
import sys

sys.path.insert(
    0, str(Path(__file__).resolve().parent.parent / "adjoint_paths_20261222")
)
from racah import I, J, step, length, invrt, kind

cap = 28
d = cap // 2
dist = {I: 0}
for k in range(d // 2):
    for v in list(dist):
        if dist[v] == k:
            for u, _ in step(v):
                dist.setdefault(u, k + 1)
nodes = sorted(dist, key=lambda x: (dist[x], x))


def cas(a):
    n = sum((v + 2) * w * l for v, w, l in zip(a, invrt(a), length))
    assert n >= 0
    return n


Path("cas").write_text(" ".join(str(cas(x)) for x in nodes) + "\n")
print(kind, d, len(nodes), cas(J))
assert kind == "F4" and len(nodes) == 127 and cas(J) == 36
