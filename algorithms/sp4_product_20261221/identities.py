"""Verify a rational basis represented by integral classes modulo Q0 boundaries, with the full detector."""

from conventions import ALG, ROOT, PRIME
from collections import Counter
from pathlib import Path
import json
import tempfile
import sys
import pickle
from flint import nmod_mat
import exact_identity_action as z
from detector import reverse, detector
from ordered import compare
from direct import forward
from cartan import shadow, cart, test

RECIPES = ALG / "sp4_quantum_checkpoint_20261204/extended-rank.json"


def freeze(path):
    data = json.loads(RECIPES.read_text())
    for i, r in enumerate(data["selected_recipes"]):
        s = z.highest(z.pfaffian(r["letters"], r["pattern"]))
        assert len(s) == r["source_terms"]
        with (path / f"{i}.bin").open("wb") as f:
            pickle.dump(s, f, 5)
        if i % 20 == 0:
            print("reconstructed", i, flush=True)
    assert i == 194


def cycle(path, selection):
    h = Counter()
    for i, n in selection:
        with (path / f"{i}.bin").open("rb") as f:
            for w, c in pickle.load(f).items():
                h[w] += n * c
    s = z.primitive(h)
    assert not z.q(s)
    assert not z.action(s, 0, 1) and not z.action(s, 1, 2)
    return s


def proof(path, direct):
    combinations = json.loads((ROOT / "cycles.json").read_text())
    assert len(combinations) == 11
    functional = reverse()
    support = set()
    values = []
    shadows = []
    for j, selection in enumerate(combinations):
        s = cycle(path, selection)
        support.update(s)
        value = sum(n * s.get(t, 0) for t, n in functional.items())
        a = shadow(s)
        assert not cart(a)
        three, number = test(a)
        assert value == 1728 * number
        print("identity", j, len(s), len(a), three, value, flush=True)
        if direct and j in {0, 9, 10}:
            assert value == forward(s)
        values.append(value)
        shadows.append(a)
    assert values[0] == 1787259483989258260605919309393920 and values[9:] == [0, 0]
    coords = sorted(set().union(*shadows))
    assert (
        nmod_mat([[a.get(t, 0) % PRIME for t in coords] for a in shadows], PRIME).rank()
        == 11
    )
    compare(support, detector(), functional)
    print("closed identities modulo boundaries", len(shadows), "rank one")
    return shadows


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("run with assertions enabled")
    with tempfile.TemporaryDirectory() as tmp:
        freeze(Path(tmp))
        proof(Path(tmp), "--forward" in sys.argv)
