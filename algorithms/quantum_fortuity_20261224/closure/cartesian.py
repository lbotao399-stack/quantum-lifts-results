"""Undotted SU(2) sources in the pinned threshold-certificate coordinates."""

from collections import Counter
from fractions import Fraction
from functools import cache
from hashlib import sha256
from io import BytesIO
from itertools import product
import json
from pathlib import Path
import subprocess
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[3]
MASKS = (1, 2, 4, 7, 6, 5, 3)
PHASES = (1, 1, 1, -1, 1, -1, 1)


def read(name, digest):
    path = ROOT / name
    raw = (
        path.read_bytes()
        if path.is_file()
        else subprocess.check_output(["git", "show", "HEAD:" + name], cwd=ROOT)
    )
    assert sha256(raw).hexdigest() == digest, name
    return raw


def data(archive, digest, name, member_digest):
    blob = read("nonperturbative-lift/contributions/" + archive, digest)
    with ZipFile(BytesIO(blob)) as z:
        raw = z.read(name)
    assert sha256(raw).hexdigest() == member_digest
    return json.loads(raw)


def source():
    info = data(
        "dot-j24-formal-completion/j24-phase7-public-full-chain.zip",
        "daa1aa82c077784f7aafb084909bc844ea5a1f6207aa7e601c584a3e049eab61",
        "j24-phase7-public-full-chain/o0_classical_certificate.json",
        "78c4eab761234f9c136a42c1481a3c92cc03887e8345545c0e6810995e019eda",
    )

    def word(v):
        e, m = v
        return tuple(i for i, k in enumerate(e) for _ in range(k)) + tuple(
            i + 12 for i in range(9) if m >> i & 1
        )

    basis = list(map(word, info["target_basis"]))
    assert len(set(basis)) == len(basis) == 9000
    primary = {basis[i]: c for i, c in info["O0"]}
    dual = {basis[i]: Fraction(c) for i, c in info["dual"]}
    assert len(primary) == 117 and all(isinstance(v, int) for v in primary.values())
    return primary, basis, dual


def sign(w):
    return (-1) ** sum(y > x for i, x in enumerate(w) for y in w[:i])


def eps(i, j, k):
    return sign((i, j, k)) if len({i, j, k}) == 3 else 0


def clean(d):
    return {k: v for k, v in d.items() if v}


def lin(p, op):
    out = Counter()
    for k, v in p.items():
        for w, c in op(k).items():
            out[w] += v * c
    return clean(out)


def add(d, w, v):
    # Colour 0,1,2 within each of the three scalars, b and three fermions.
    odds = tuple(x for x in w if x >= 12)
    if len(odds) == len(set(odds)):
        d[tuple(sorted(w))] += v * sign(odds)


def mul(a, b):
    out = Counter()
    for u, x in a.items():
        for v, y in b.items():
            add(out, u + v, x * y)
    return clean(out)


@cache
def q0(w):
    out = Counter()
    s = 1
    for k, z in enumerate(w):
        if z < 9:
            continue
        a = z % 3
        b, c = (a + 1) % 3, (a + 2) % 3
        for x, y, v in [(b, c, 1), (c, b, -1)]:
            if z < 12:
                for i in range(3):
                    add(out, w[:k] + (3 * i + x, 12 + 3 * i + y) + w[k + 1 :], s * v)
            else:
                i = z // 3 - 4
                add(
                    out,
                    w[:k] + (3 * ((i + 1) % 3) + x, 3 * ((i + 2) % 3) + y) + w[k + 1 :],
                    s * v,
                )
        if z >= 12:
            s = -s
    return clean(out)


def translate(w, slot):
    """Append a flavour on the right, including the b=-x123 sign."""
    out = Counter()
    s = 1
    for i, x in enumerate(w):
        j, a = divmod(x, 3)
        if j < 3 and slot != j:
            k = 3 - j - slot
            add(out, w[:i] + (3 * (k + 4) + a,) + w[i + 1 :], s * eps(j, slot, k))
        if j == 4 + slot:
            add(out, w[:i] + (9 + a,) + w[i + 1 :], -s)
        if j >= 4:
            s = -s
    return clean(out)


def delta(w):
    """Trace contraction Delta_1 in the threshold coordinates."""
    out = Counter()
    for i in range(3):
        for x, y in [(i, 9 + i), (15 + i, 18 + i)]:
            if x in w and y in w:
                q = list(w)
                q.remove(x)
                q.remove(y)
                s = 1 if x < 12 else (-1) ** (w.index(y) - w.index(x))
                out[tuple(q)] -= 2 * w.count(x) * w.count(y) * s
    return clean(out)


def inputs(m, top):
    """All possible multisets for a primitive, with or without three translations."""
    for t in range(5) if top else range(-1, 4):
        b = m + t
        if b < 0:
            continue
        for p in product(range(4), repeat=3):
            if sum(p) != (9 if top else 6) - 2 * t:
                continue
            low = t - (4 if top else 2)
            ns = (m + low + p[0], low + p[1], low + p[2])
            if min(ns) < 0:
                continue
            yield tuple(j for j, i in enumerate(ns + (b,) + p) for _ in range(i))


def dressed(primary, m, top):
    """Integer numerator of 2^m w^m O_0 or its triple translate."""
    p = primary
    if top:
        for i in range(3):
            p = lin(p, lambda w: translate(w, i))
    for _ in range(m):
        p = mul(p, GRAVITON)
    return p


GRAVITON = {(i + x, j + x): -1 for x in range(3) for i, j in [(0, 9), (15, 18)]}
