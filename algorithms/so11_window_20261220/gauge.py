"""Remove the explicitly known null directions before exact reconstruction."""

from endone import *


def write_gauge(s):
    t = (tuple(ord(i) - 64 for i in s), 0)
    X, n = offset({(op, w, u, i): basis(w, u)[0] for op, w, u, i in oddinputs(t, 12)})
    cols, m = offset(
        {(w, k): basis(w, t)[0] for k in (12, 13, 14) for w in generators(sum(t[0]), k)}
    )
    print("start", s, n, m, flush=True)
    z = [{} for _ in range(n)]
    for op, k in [("cut", 12), ("U", 13)]:
        B, q, w = equations(t, k, "blocks")
        Y = [None] * q
        for (v, f), r in w.items():
            j = cols[v, k + (f == "U")]
            assert len(j) == len(r)
            for i, h in zip(r, j):
                Y[i] = h
        for (a, r, f), R in B.items():
            col = X[op, a, r, f]
            assert len(col) == len(R)
            for i, e in zip(col, R):
                z[i] = {Y[j]: v for j, v in e.items() if v}
    with open(s + ".gauge", "w") as f:
        f.write(f"{n} {m}\n")
        for row in z:
            l = lcm(*(int(v.denominator) for v in row.values()))
            a = {i: int(v * l) for i, v in row.items()}
            g = gcd(*a.values())
            f.write(
                str(len(a))
                + " "
                + " ".join(f"{i} {v // g}" for i, v in a.items())
                + "\n"
            )
    stamp("gauge", s, n, m, sum(map(len, z)))


if __name__ == "__main__":
    write_gauge(sys.argv[1])
