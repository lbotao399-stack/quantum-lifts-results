"""Reduce the products on all rows, then solve the common change of lifts."""

from math import factorial
from basis import cat, load, pick, piv, Q, solve, stack, take, unpack, write


def joint(tag):
    X = load(tag + ".x")
    A = unpack(load("../B/" + tag + ".traces"), tag)
    a = load("../B/" + tag + ".certificate")
    c = pick(a, range(a.nrows() - A.ncols(), a.nrows()))
    assert not c[0, 0]
    y = X - take(A, [0]) + A * c
    u = unpack(load("../C/" + tag + ".traces"), tag)
    h = load("../C/" + tag + ".certificate")
    beta = h[h.nrows() - 1, 0]
    z = u * beta
    angle = Q(18, 35) if tag == "FCCB" else Q(3, 4)
    M = solve(load(tag + ".chart"), cat(y, z * angle, load(tag + ".v")))
    key = pick(M, range(55, 63))
    print(tag, "orthogonal", c.transpose(), "symplectic", beta, "angle", angle)
    for i in range(8):
        for j in [0, 1]:
            key[i, j] *= 2**12 * factorial(12)
    print(tag, "products", take(key, [0, 1]).transpose())
    write(tag + ".quot", key)
    return key


def run():
    f, g = map(joint, ["FCCB", "EDCB"])
    M = stack(f, g)
    r = take(M, [0])
    shifts = take(M, range(2, 15))
    design = take(M, range(1, 15))
    assert piv(shifts) == [0, 1, 2, 4, 5, 8] and len(piv(M)) == 7
    a = solve(design, r)
    assert a[0, 0] != 0 and r == design * a
    print("common solution", a.transpose())
    write("solution", a)
    return f, g, a
