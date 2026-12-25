"""The same compact Lie-algebra construction over Q. Every row operation uses FLINT."""

from pathlib import Path
from types import ModuleType
import ast
import os
import numpy as np
from flint import fmpq as Q, fmpq_mat as Matrix
from colour_norm import tables

A = tables.A
B = tables.ROOT


def lift(M):
    return Matrix(M.shape[0], M.shape[1], M.ravel().tolist())


def array(m):
    return np.array(m.entries(), dtype=object).reshape(m.nrows(), m.ncols())


def inv(x):
    return Q(1) / x


def pivs(M):
    if not min(M.shape):
        return []
    a, r = lift(M.T).rref()
    return array(a)[:r, :].astype(bool).argmax(axis=1).tolist()


def ranks(M):
    return lift(M).rank()


def inverse(M):
    return array(lift(M).inv())


def ker(M):
    if not M.shape[0]:
        return np.eye(M.shape[1], dtype=object)
    a, r = lift(M).rref()
    E = array(a)[:r]
    cols = E.astype(bool).argmax(axis=1).tolist()
    free = [i for i in range(M.shape[1]) if i not in cols]
    T = np.eye(M.shape[1], dtype=object)[:, free]
    T[cols, :] = -E[:, free]
    assert not (M @ T).any()
    return T


class Lift(ast.NodeTransformer):
    def visit_BinOp(self, node):
        self.generic_visit(node)
        if (
            isinstance(node.op, ast.Mod)
            and isinstance(node.right, ast.Name)
            and node.right.id == "P"
        ):
            return node.left
        return node

    def visit_AugAssign(self, node):
        self.generic_visit(node)
        if (
            isinstance(node.op, ast.Mod)
            and isinstance(node.value, ast.Name)
            and node.value.id == "P"
        ):
            return ast.copy_location(ast.Pass(), node)
        return node

    def visit_Attribute(self, node):
        self.generic_visit(node)
        if (
            isinstance(node.value, ast.Name)
            and node.value.id == "np"
            and node.attr == "int64"
        ):
            return ast.copy_location(ast.Name(id="object", ctx=ast.Load()), node)
        return node


def execute(s, path, mods):
    tree = Lift().visit(ast.parse(s, str(path)))
    exec(compile(tree, str(path), "exec"), mods)


def prepare():
    os.environ["WINDOW_COLOURS"] = "3"
    tables.setup("SU3", 30, 251)
    module = ModuleType("rational_colour")
    path = A / "colour.py"
    src = path.read_text()
    src = src[: src.index("def inv(x):")] + src[src.index("def ident(m):") :]
    src = src[: src.index("def fm(M):")] + src[src.index("def left(M):") :]
    src = src[: src.index("def ker(M):")] + src[src.index("def orthg(G):") :]
    src = src.replace("int(V[:, j] @ G @ V[:, j] % P)", "(V[:, j] @ G @ V[:, j] % P)")
    env = vars(module)
    env.update(inv=inv, pivs=pivs, inverse=inverse, ranks=ranks, ker=ker)
    execute(src, path, env)
    path = B / "tables.py"
    src = path.read_text()
    env = vars(tables).copy()
    env.update(b=module, P=0, export=export)
    s = src[src.index("def adjoint_flip()") :]
    s = s.replace("    setup(group, level, prime)", "")
    marker = '    with open(output, "w") as writer:'
    assert s.count(marker) == 1
    s = s.replace(marker, "    export(b,nodes,edge,outgoing,P)\n" + marker)
    execute(s, path, env)
    env["build"]("SU3", 30, 0, 1, "adjoint")


def export(b, nodes, edge, outgoing, P):
    with open("metric", "w") as out:
        print("1 1/6", file=out)
        for i in range(len(nodes)):
            for j in sorted(set(j for j, h in outgoing(i))):
                m, size = edge(i, j)
                forms = []
                for r in nodes[j][0]:
                    G = b.z(size, size)
                    for (w, x, h), v in m.items():
                        if x == r:
                            G = G + b.high(w, x)[h][0] * np.outer(v, v)
                    forms.append(G)
                assert all((forms[0] == v).all() for v in forms)
                assert b.ranks(G) == size
                print(i, j, size, *G.ravel(), file=out)
        print(-1, file=out)
    path = Path(__file__).parent / "ordered.py"
    src = path.read_text()
    ns = dict(__file__=str(path))
    execute(src[: src.index("def read_source(")], path, ns)
    from ordered import read_source

    ns["read_source"] = read_source
    a = b.z(8, 3, 3)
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
    dual = a.reshape(8, 9) @ a.transpose(0, 2, 1).reshape(8, 9).T
    ns["traces"](b, nodes, edge, outgoing, P, a, dual)


if __name__ == "__main__":
    prepare()
