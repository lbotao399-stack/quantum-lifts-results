from pathlib import Path
import sys, os, time
from racah import (
    I,
    P,
    wd,
    Fadj,
    left,
    cache,
    z,
    ranks,
    inv,
    np,
    kind,
    step,
    high,
    local,
    layers as distances,
)
import types

t0 = time.process_time()
path = Path(__file__).resolve().parent.parent / (
    "g2_d2_20261219" if kind == "G2" else "su_windows_20261220"
)
sys.path.insert(0, str(path))
s = (path / "colour.py").read_text().replace("P = 251", "P = " + str(P))
old = types.ModuleType("old")
os.environ["WINDOW_COLOURS"] = "4"
if kind not in ("G2", "A3"):
    # Reuse the original full simultaneous-kernel calculation with this root data.
    # Apply the two Kronecker factors separately on the adjoint square.
    s = "from adj import *\nwt=weight\n" + s[s.index("@cache\ndef pairs") :]
    s = (
        s[: s.index("        out += (")]
        + """        a=a.reshape(ncol,ncol,-1)
        M=np.einsum('ij,jkl->ikl',Fadj[i],a)+np.einsum('ij,kjl->kil',Fadj[i],a)
        out+=M.reshape(ncol*ncol,a.shape[2])@wt(J,d)[3][i]
"""
        + s[s.index("    return out % P", s.index("        out += (")) :]
    )
exec(compile(s, str(path / "colour.py"), "exec"), old.__dict__)
assert old.wd == wd and np.array_equal(old.Fadj, Fadj)


@cache
def matrix(a, b):
    V = np.array(high(a, b)).T
    U = np.hstack([old.lead(a, b, i, I) for i in range(len(V.T))])
    M = left(V) @ U % P
    assert np.array_equal(V @ M % P, U)
    assert ranks(M) == M.shape[1]
    return M


n = int(sys.argv[1])
layers = distances(n)
pairs = [
    (a, c)
    for a in layers
    for c in {c for b, _ in step(a) for c, _ in step(b)}
    if c in layers and layers[a] + layers[c] + 2 <= n
]
before = time.process_time()
for a, c in pairs:
    old.local(a, c)
t1 = time.process_time()


def faster():
    return [local(a, c) for a, c in pairs]


new = faster()
t2 = time.process_time()
scale = None
paths = 0
for (a, c), (p, T, B) in zip(pairs, new):
    t, U, D = old.local(a, c)
    assert len(p) == len(t)
    X = z(len(p), len(t))
    for j, (b, i, l) in enumerate(p):
        for k, (v, r, s) in enumerate(t):
            if b == v:
                X[j, k] = matrix(a, b)[i, r] * matrix(b, c)[l, s] % P
    assert ranks(X) == len(p)
    assert np.array_equal(T @ X % P, X @ U % P)
    if B.shape[1]:
        W = B @ matrix(a, c) % P
        V = X @ D % P
        if scale is None:
            i, j = np.argwhere(W)[0]
            scale = int(V[i, j]) * inv(int(W[i, j])) % P
        assert scale and np.array_equal(W * scale % P, V)
    paths += len(p)
print(
    kind,
    P,
    n,
    len(pairs),
    paths,
    "bracket factor",
    scale,
    "old CPU",
    t1 - before,
    "new CPU",
    t2 - t1,
    "old setup",
    before - t0,
)
