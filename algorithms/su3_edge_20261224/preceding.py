"""Bound the preceding quotient at length 21 using finite minors."""

from pathlib import Path
import sys
import numpy as np
from flint import fmpz

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "su3_residue_20261224"))
from cartan import (
    order,
    pair,
    symmetric,
    rows,
    lists,
    act,
    charge,
    normalize,
    plus,
    clear,
)
from diagonal import columns, rref, PRIME


def swaps(w, kind):
    if kind == "spin":
        return normalize(tuple((j & 7) + 4 * (j & 8) + (j & 32) // 4 for j in w))
    assert kind == "flavour"
    y, s = normalize(tuple((j & ~6) + 2 * (j & 2) + (j & 4) // 2 for j in w))
    return y, s * (-1) ** sum((j & 6) == 6 for j in w)


def relations():
    lines = Path(__file__).with_name("lowerings.tsv").read_text().splitlines()
    for line in lines[1:]:
        kind, z, t = line.split("\t")
        k = tuple(map(int, z.split())), tuple(map(int, t.split()))
        assert all(normalize(w) == (w, 1) for w in k)
        assert len(k[1]) % 2 == 0 and len(k[0]) + len(k[1]) == 21
        if kind in ("spin", "flavour"):
            d, x = swaps(k[0], kind)
            u, y = swaps(k[1], kind)
            p = plus({k: 1}, {(d, u): x * y})
        else:
            b, a = map(int, kind.split("->"))
            assert b in (1, 2, 4) and a in (2, 4, 8, 32) and b < a
            p = act({k: 1}, a, b)
        assert p and all(charge(x + y) == (18, 7, 7, 1, 1) for x, y in p)
        yield p


def eliminate(P=PRIME):
    bound = 68
    assert fmpz(P).is_prime()
    W = sorted((w[1:] for w in lists(8)), key=order, reverse=True)
    assert len(W) == len(set(W)) == 726
    assert all(charge(w) == (18, 7, 7, 1, 1) for w in W)
    assigned = {}
    constraints = []
    N = 0
    total = unpaired = 0
    for w in W:
        data, dims = rows(w)
        total += len(data)
        known = []
        unknown = []
        mat = []
        for row in data:
            key = row[0]
            cen, sm = key
            p = pair(sm)
            if not p:
                if not symmetric(key):
                    unknown.append(row)
                continue
            if len(p) == 1:
                continue
            out = None
            assert sum(map(abs, p.values())) * P < 2**62
            for sm2, v in p.items():
                if sm2 == sm:
                    continue
                # The term order is multiplicative for sorted words at
                # fixed length. Check the actual continuation too.
                assert order(tuple(sorted(cen + sm2))) > order(w)
                val = assigned.get((cen, sm2))
                if val is not None:
                    if out is None:
                        out = -v * val
                    else:
                        out -= v * val
            if out is None or not np.any(out % P):
                continue
            if symmetric(key):
                constraints.append(out % P)
            else:
                assigned[key] = out % P
                known.append(row)
                mat.append(out % P)
        if not unknown and not known:
            continue
        n = len(unknown)
        unpaired += n
        A = columns(unknown + known, dims, P)
        C = A[:, :n]
        if known:
            assert len(mat) * P**2 < 2**62
            C = np.concatenate([C, A[:, n:] @ np.array(mat)[:, :N] % P], axis=1)
        M, piv = rref(C, P)
        rank = sum(j < n for j in piv)
        new = n - rank
        for z in M[rank:]:
            constraints.append(np.pad(z[n:], (0, bound - len(z[n:]))))
        if not new and not known:
            continue
        free = sorted(set(range(n)) - set(piv))
        assert N + new <= bound
        for idx, j in enumerate(free):
            val = np.zeros(bound, dtype=np.int64)
            val[N + idx] = 1
            assigned[unknown[j][0]] = val
        for z, j in zip(M[:rank], piv[:rank], strict=True):
            val = np.zeros(bound, dtype=np.int64)
            if known:
                val[:N] = -z[n:]
            if new:
                val[N : N + new] = -z[free]
            if val.any():
                assigned[unknown[j][0]] = val % P
        N += new
    M, piv = rref(np.array(constraints)[:, :N], P)

    assert N == 68 and len(piv) == 10
    print(
        "Length 21: lists, total rows, unpaired, free before relations, compatibility rank:",
        len(W),
        total,
        unpaired,
        N,
        len(piv),
    )
    return assigned, constraints, M, piv


def run():
    P = PRIME
    assigned, constraints, M, piv = eliminate()
    N = bound = M.shape[1]
    before = N - len(piv)
    count = 0
    for p in relations():
        count += 1
        constraints.append(
            sum(
                (v * assigned[k] for k, v in p.items() if k in assigned),
                start=np.zeros(bound, dtype=np.int64),
            )
            % P
        )
    remaining = N - len(rref(np.array(constraints))[1])
    assert before == 58 and count == 55 and remaining == 3
    print("Additional independent lowerings and swaps:", count)
    print("Upper bound on undetected highest classes at level 70:", remaining)
    clear()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    run()
