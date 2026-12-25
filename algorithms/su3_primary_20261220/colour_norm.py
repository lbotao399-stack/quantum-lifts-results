"""Chevalley tensor path form and native two basic tensors, without a change of adjoint norm."""

from pathlib import Path
import sys
import inspect
import numpy as np

base = Path(__file__).resolve().parent.parent / "frontier_20261220"
sys.path.insert(0, str(base))
import tables  # noqa: E402


def export(b, nodes, edge, outgoing, P):
    def unique(i, j):
        f, n = edge(i, j)
        assert n == 1
        return {k: int(v[0]) for k, v in f.items() if v[0]}

    # Actual adjoint basis on defining matrices.
    a = np.zeros((8, 3, 3), np.int64)
    a[0, 0, 2] = 1
    for x in b.adj:
        if x == b.I:
            continue
        for i, u in enumerate(b.prev(x)):
            if u not in b.wd:
                continue
            E = b.z(3, 3)
            E[i + 1, i] = 1
            C = a[b.wd[u]]
            a[b.wd[x]] += (
                b.adj[x][3][i].T @ (E @ C - C @ E).reshape(len(C), -1)
            ).reshape(len(b.wd[x]), 3, 3)
    a %= P
    assert not ((a.reshape(8, 9) @ a.reshape(8, 9).T - b.Gadj) % P).any()
    # Paths connecting the trivial line to adjoint and back.
    (i,) = set(j for j, h in outgoing(0))
    (j,) = set(j for j, h in outgoing(1))
    assert i != j and nodes[i][0] == nodes[j][0] == (b.J,)

    def pair(u, v):
        out = b.z(8, 8)
        for (nu, x, edge_index), coeff in unique(u, v).items():
            assert nu == b.J
            for w, (d, f) in b.high(nu, x)[edge_index][1].items():
                out[np.ix_(b.wd[w], b.wd[d])] += f * coeff
        return out % P

    (z,) = unique(0, i).values()
    A = pair(i, 0) * z % P
    dual = np.einsum("ijk,lkj->il", a, a) % P
    assert not ((A @ dual - b.ident(8) * (A @ dual)[0, 0]) % P).any()
    quadratic = b.inv(int((A @ dual)[0, 0] % P))
    assert ((quadratic * A @ dual) % P == b.ident(8)).all()
    # To reach the cubic odd singlet, the first two sites couple to the
    # adjoint with flipped sign. Lower the symmetric highest column.
    f = pair(i, j)
    assert not ((f - f.T) % P).any()
    tensor = np.zeros((8, 8, 8), np.int64)
    tensor[0] = f
    for x in b.adj:
        if x == b.I:
            continue
        for u, d in enumerate(b.prev(x)):
            if d not in b.wd:
                continue
            B = b.Fadj[u]
            Y = tensor[b.wd[d]]
            tensor[b.wd[x]] += (
                b.adj[x][3][u].T @ (B @ Y + Y @ B.T).reshape(len(Y), -1)
            ).reshape(len(b.wd[x]), 8, 8)
        tensor[b.wd[x]] %= P
    H = np.einsum("kij,kl->ijl", tensor, pair(j, 1)) * z % P
    lowered = np.einsum("ijk,ir,js,kt->rst", H, dual, dual, dual, optimize=True) % P
    U = np.einsum("ijk,ukl,vlj->iuv", a, a, a, optimize=True) % P
    Q = (U + U.swapaxes(1, 2)) * b.inv(2) % P
    idx = np.argwhere(Q)[0]
    triple = int(Q[tuple(idx)]) * b.inv(int(lowered[tuple(idx)])) % P
    assert not ((triple * lowered - Q) % P).any()
    print("trace coordinates", quadratic, triple)
    from ordered import traces

    traces(b, nodes, edge, outgoing, P, a, dual)
    with open("metric", "w") as out:
        print(quadratic, triple, file=out)
        for i in range(len(nodes)):
            for j in sorted(set(j for j, h in outgoing(i))):
                m, size = edge(i, j)
                forms = []
                for r in nodes[j][0]:
                    G = b.z(size, size)
                    for (w, x, h), v in m.items():
                        if x == r:
                            G = (G + b.high(w, x)[h][0] * np.outer(v, v)) % P
                    forms.append(G)
                assert all((forms[0] == v).all() for v in forms)
                assert b.ranks(G) == size
                print(i, j, size, *G.ravel(), file=out)
        print(-1, file=out)


def main(prime):
    s = inspect.getsource(tables.build)
    place = '    with open(output, "w") as writer:'
    assert s.count(place) == 1
    s = s.replace(place, "    export(b,nodes,edge,outgoing,P)\n" + place)
    env = vars(tables)
    env["export"] = export
    exec(s, env)
    tables.build("SU3", 30, prime, 1, "adjoint")


if __name__ == "__main__":
    main(int(sys.argv[1]))
