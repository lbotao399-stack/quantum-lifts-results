"""Native positive symmetry derivations, without a sector or colour rank.

Letters are (z_plus, z_minus, ordered_theta_subset), in the repository's
Taylor-coefficient convention.  The two translations, three odd translations
and six positive odd linear substitutions act on full weight spaces.  Applying
these only to highest-weight vectors of the predecessor is not a complete
descendant calculation; the caller must supply all predecessor weight vectors
or a proved complete compact-group decomposition.

These are classical Q0 chain maps on invariant traces.  No commutation with a
quantum Qr or physical all-coupling Ward identity is assumed here.
"""
from __future__ import annotations

from collections import Counter
from functools import lru_cache


def parity(letter):
    return (len(letter[2]) + 1) % 2


def operators():
    """All eleven positive noncompact generators, as explicit specifications."""
    return ([("z_translation", spin, None) for spin in (0, 1)]
            + [("theta_translation", None, flavour) for flavour in range(3)]
            + [("odd_linear", spin, flavour) for spin in (0, 1)
               for flavour in range(3)])


def operator_parity(operator):
    kind, _, _ = operator
    if kind not in ("z_translation", "theta_translation", "odd_linear",
                    "odd_linear_reverse"):
        raise ValueError("Unknown native symmetry generator")
    return int(kind != "z_translation")


def charge_shift(operator):
    kind, spin, flavour = operator
    operator_parity(operator)
    shift = [0] * 5
    if kind == "z_translation":
        if spin not in (0, 1) or flavour is not None:
            raise ValueError("A z translation has one dotted axis")
        shift[spin] = 1
    elif kind == "theta_translation":
        if spin is not None or flavour not in range(3):
            raise ValueError("An odd translation has one flavour axis")
        shift[flavour + 2] = 1
    else:
        if spin not in (0, 1) or flavour not in range(3):
            raise ValueError("An odd linear generator has dotted and flavour axes")
        orientation = 1 if kind == "odd_linear" else -1
        shift[spin], shift[flavour + 2] = orientation, -orientation
    return tuple(shift)


@lru_cache(None)
def on_letter(letter, operator):
    """Return a coefficient and letter, or (0, None), with no renormalization."""
    kind, spin, flavour = operator
    charge_shift(operator)
    a, b, theta = letter
    if not (isinstance(a, int) and isinstance(b, int) and a >= 0 and b >= 0
            and tuple(sorted(set(theta))) == theta
            and all(i in range(3) for i in theta)
            and a + b + len(theta) > 0):
        raise ValueError("Not an admissible native relative Taylor letter")
    if kind == "z_translation":
        return (a, b)[spin] + 1, (a + int(spin == 0), b + int(spin == 1), theta)
    sign = (-1) ** sum(i > flavour for i in theta)
    if kind == "theta_translation":
        if flavour in theta:
            return 0, None
        return sign, (a, b, tuple(sorted((*theta, flavour))))
    if kind == "odd_linear":
        if flavour not in theta:
            return 0, None
        return sign * ((a, b)[spin] + 1), (
            a + int(spin == 0), b + int(spin == 1),
            tuple(i for i in theta if i != flavour))
    if not (a, b)[spin] or flavour in theta:
        return 0, None
    return sign, (a - int(spin == 0), b - int(spin == 1),
                  tuple(sorted((*theta, flavour))))


def apply(row, operator, canonical):
    """Apply the graded derivation to an arbitrary invariant multitrace row.

    ``canonical`` is an explicitly supplied native signed canonicalizer.  The
    routine imports no archived basis, finite relations, candidate or answer.
    """
    degree = operator_parity(operator)
    result = Counter()
    for multi, coefficient in row.items():
        preceding = 0
        for i, trace in enumerate(multi):
            for j, letter in enumerate(trace):
                factor, changed = on_letter(letter, operator)
                if factor:
                    raw = (multi[:i] + (trace[:j] + (changed,) + trace[j + 1:],)
                           + multi[i + 1:])
                    sign, word = canonical(raw)
                    if sign:
                        result[word] += (coefficient * factor * sign
                                         * (-1) ** (degree * preceding))
                preceding += parity(letter)
    return {word: value for word, value in result.items() if value}


def immediate_predecessors(weight):
    """All nonnegative *weight* predecessors; no highest-weight restriction."""
    if len(weight) != 5 or any(not isinstance(v, int) or v < 0 for v in weight):
        raise ValueError("Expected five nonnegative native charges")
    output = []
    for operator in operators():
        predecessor = tuple(value - change for value, change in
                            zip(weight, charge_shift(operator), strict=True))
        if min(predecessor) >= 0:
            output.append({"operator": operator, "weight": predecessor,
                           "length_change": 0,
                           "requires_complete_weight_space": True})
    return output
