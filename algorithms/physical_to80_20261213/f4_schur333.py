"""Independent exact exterior-character determinant for the F4 scalar shape333.

No state, cochain, invariant tensor, or projection operator is constructed.
The input is the native52-dimensional metric Lie algebra. All character
multiplications use integer polynomials; highest multiplicities use the full
Weyl alternant, separately from the production character route.
"""

import base64
from collections import Counter
from fractions import Fraction
import gzip
from hashlib import sha256
import json
from math import comb, prod
from pathlib import Path
from time import process_time

import flint


ROOT = Path(__file__).resolve().parents[2]
INPUT = ROOT / "algorithms/f4_seventh_extension_20261212/native.b64"
raw = base64.b64decode(INPUT.read_bytes())
assert sha256(raw).hexdigest() == "2246b69a5339fbeccecbdbe9551dbe863b161ac347077cf0c24eafd91c6af26b"
native = json.loads(gzip.decompress(raw))
brackets = [[{} for _ in range(52)] for _ in range(52)]
for i, j, row in native["brackets"]:
    brackets[i][j] = dict(row)
    brackets[j][i] = {k: -v for k, v in row}
raw_weights = [tuple(brackets[h][i].get(i, 0) for h in range(4)) for i in range(52)]
inverse = {(i, j): Fraction(v) for i, j, v in native["inverse"]}
coroots = []
for e, f in zip(native["raising"], native["lowering"]):
    h = brackets[e][f]
    denominator = sum(v * raw_weights[e][k] for k, v in h.items())
    coroots.append(tuple(Fraction(2 * h.get(k, 0), denominator) for k in range(4)))


def dynkin(weight):
    result = tuple(sum(a * b for a, b in zip(weight, h)) for h in coroots)
    assert all(x.denominator == 1 for x in result)
    return tuple(map(int, result))


def plus(a, b):
    return tuple(x + y for x, y in zip(a, b))


def minus(a, b):
    return tuple(x - y for x, y in zip(a, b))


weights = list(map(dynkin, raw_weights))
simple = [weights[e] for e in native["raising"]]
assert simple == [(2, -1, 0, 0), (-1, 2, -2, 0), (0, -1, 2, -1), (0, 0, -1, 2)]


def reflect(weight, i):
    return tuple(x - weight[i] * y for x, y in zip(weight, simple[i]))


def native_weight(labels):
    rows = [list(h) + [Fraction(value)] for h, value in zip(coroots, labels)]
    for i in range(4):
        j = next(j for j in range(i, 4) if rows[j][i])
        rows[i], rows[j] = rows[j], rows[i]
        pivot = rows[i][i]
        rows[i] = [x / pivot for x in rows[i]]
        for j in range(4):
            if j != i:
                factor = rows[j][i]
                rows[j] = [x - factor * y for x, y in zip(rows[j], rows[i])]
    return tuple(row[-1] for row in rows)


def inner(a, b):
    return sum(x * y * inverse.get((i, j), 0)
               for i, x in enumerate(a) for j, y in enumerate(b))


rho = (1, 1, 1, 1)
raw_rho = native_weight(rho)
positive_roots = [w for w in raw_weights[4:] if w > (0, 0, 0, 0)]
assert len(positive_roots) == 24
assert tuple(sum(w[i] for w in positive_roots) for i in range(4)) == tuple(2 * x for x in raw_rho)


def dimension(labels):
    highest = native_weight(plus(labels, rho))
    answer = prod(inner(highest, root) / inner(raw_rho, root) for root in positive_roots)
    assert answer.denominator == 1
    return int(answer)


started = process_time()
exterior = [Counter({(0, 0, 0, 0): 1})] + [Counter() for _ in range(5)]
for weight in weights:
    for degree in range(5, 0, -1):
        exterior[degree].update({plus(v, weight): n for v, n in exterior[degree - 1].items()})
for degree, character in enumerate(exterior):
    assert sum(character.values()) == comb(52, degree)

# Shift each exterior degree k by(2k,2k,2k,2k). Every determinant term has
# degree9, so all five products have the same removable shift(18,18,18,18).
context = flint.fmpz_mpoly_ctx.get(("w0", "w1", "w2", "w3"), "lex")
polynomials = [context.from_dict({tuple(x + 2 * degree for x in weight): n
                                for weight, n in character.items()})
               for degree, character in enumerate(exterior)]
print(json.dumps({"stage": "exterior_characters", "supports": list(map(len, exterior)),
                  "cpu_seconds": process_time() - started}), flush=True)

terms = [
    (1, (3, 3, 3)),
    (-2, (2, 3, 4)),
    (1, (1, 4, 4)),
    (1, (2, 2, 5)),
    (-1, (1, 3, 5)),
]
result = context.from_dict({})
for sign, factors in terms:
    current = polynomials[factors[0]]
    for degree in factors[1:]:
        current *= polynomials[degree]
    result += sign * current
    print(json.dumps({"stage": "determinant_term", "sign": sign, "factors": factors,
                      "cpu_seconds": process_time() - started}), flush=True)
character = {tuple(int(x) - 18 for x in weight): int(n) for weight, n in result.to_dict().items()}
assert min(character.values()) > 0
hook_dimension = prod(Fraction(52 + j - i, 7 - i - j) for i in range(1, 4) for j in range(1, 4))
assert hook_dimension.denominator == 1
assert sum(character.values()) == hook_dimension == 321034823460
for weight, count in character.items():
    for i in range(4):
        assert character[reflect(weight, i)] == count

# The complete Weyl orbit of rho is regular and carries an unambiguous sign.
alternant = {rho: 1}
pending = [rho]
for weight in pending:
    for i in range(4):
        reflected = reflect(weight, i)
        if reflected in alternant:
            assert alternant[reflected] == -alternant[weight]
        else:
            alternant[reflected] = -alternant[weight]
            pending.append(reflected)
assert len(alternant) == 1152
assert sum(alternant.values()) == 0
decomposition = []
for weight in sorted(w for w in character if min(w) >= 0):
    shifted = plus(weight, rho)
    copies = sum(sign * character.get(minus(shifted, point), 0)
                 for point, sign in alternant.items())
    assert copies >= 0, (weight, copies)
    if copies:
        decomposition.append({"highest_weight": list(weight), "multiplicity": copies,
                              "dimension": dimension(weight)})
assert sum(row["multiplicity"] * row["dimension"] for row in decomposition) == hook_dimension

character_bytes = json.dumps([[list(w), n] for w, n in sorted(character.items())],
                            separators=(",", ":")).encode()
answer = {
    "passed": True,
    "input_compressed_sha256": sha256(raw).hexdigest(),
    "method": "Exact integer exterior-character Jacobi-Trudi determinant and full1152-term Weyl alternant",
    "shape": [3, 3, 3],
    "scalar_dimension": int(hook_dimension),
    "exterior_supports": list(map(len, exterior)),
    "character_support": len(character),
    "character_sha256": sha256(character_bytes).hexdigest(),
    "irreducible_types": len(decomposition),
    "irreducible_copies": sum(row["multiplicity"] for row in decomposition),
    "decomposition": decomposition,
}
Path(__file__).with_name("f4_schur333.json").write_text(json.dumps(answer, indent=2) + "\n")
print(json.dumps({"stage": "finished", "passed": True, "types": len(decomposition),
                  "copies": answer["irreducible_copies"], "cpu_seconds": process_time() - started}), flush=True)
