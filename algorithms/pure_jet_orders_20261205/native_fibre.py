"""Construct a complete finite-colour SU correction fibre directly from native charges and length."""
import argparse
from collections import defaultdict
from fractions import Fraction
import fcntl
from hashlib import sha256
import json
from pathlib import Path

from flint import fmpq_mat

from correction_system import CorrectionSystem, HERE, is_zero, native_interval
from cochains import Space, cochain, pivots
from fan_action import act_word
from filtered import columns, join, kernel, packed, unpacked
from pipeline import encoded, frame, save, step


def arrow(source, target, order, colours):
    from su_trace_adapter_v1 import differential
    from su_quantum_integer_v1 import act

    images, formal_entries = {}, []
    for j, word in enumerate(source.all_words):
        if order == 0:
            expansion = differential({word: 1})
        elif order <= 2:
            expansion = act({word: 1}, order, colours) if sum(map(len, word)) >= order+1 else {}
        else:
            expansion = act_word(word, order, colours)
        values = defaultdict(Fraction)
        for w, coefficient in sorted(expansion.items()):
            formal_entries.append([target.index[w], j, str(coefficient)])
            for i, factor in target.finite[w]:
                values[i] += factor * coefficient
        images[word] = {i: c for i, c in values.items() if c}

    for word in source.all_words:
        restored = defaultdict(Fraction)
        for j, coefficient in source.finite[word]:
            for i, value in images[source.basis[j]].items():
                restored[i] += coefficient * value
        if images[word] != {i: c for i, c in restored.items() if c}:
            raise ArithmeticError(f"Q{order} violates a finite-colour trace relation")
    return {
        "formal": {"shape": [len(target.all_words), len(source.all_words)], "entries": formal_entries},
        "finite": {"shape": [len(target.basis), len(source.basis)],
                   "entries": [[i, j, str(c)] for j, w in enumerate(source.basis)
                               for i, c in sorted(images[w].items())]},
    }


def incoming(system, target, outgoing):
    """All parents producing zero in the earlier rows and their images in the selected target."""
    records = []
    earlier = fmpq_mat(system.targets[target], 0)
    for order in range(target+1):
        start = target-order
        grades = range(start, target)
        lower = CorrectionSystem(system.sources[start:target], system.targets[start:target],
                                 {(i-start, j-start): b for (i,j), b in system.blocks.items()
                                  if start <= j <= i < target}) if order else None
        image = fmpq_mat(system.targets[target], 0)
        if lower is not None:
            _, _, free, ok = lower.solve([fmpq_mat(n, 1) for n in lower.targets])
            if not ok:
                raise ArithmeticError("Inconsistent homogeneous parent equations")
            terminal = fmpq_mat(system.targets[target], 0)
            for j in grades:
                terminal = join(terminal, system.block(target, j))
            image = terminal * free
        image = join(image, system.block(target, target))
        basis = columns(image, pivots(image))
        if not is_zero(outgoing * basis) or join(basis, earlier).rank() != basis.ncols():
            raise ArithmeticError("Incoming images violate classical closure or page inclusion")
        records.append({"order": order, "rank": basis.ncols()-earlier.ncols(),
                        "cumulative_rank": basis.ncols(), "image_basis": packed(basis)})
        earlier = basis
    return records


def run(repository, colours, weight, length, folder, rhs=None):
    if type(colours) is not int or colours < 3:
        raise ValueError("Supply an SU defining dimension of at least three")
    interval = native_interval(weight, length)
    grade = [row["weight"] for row in interval].index(list(weight))
    files = [Path(__file__).resolve(), *(HERE / name for name in (
        "correction_system.py", "fan_action.py", "fan_moments.py")),
        *(HERE.parent / "charge_fibre_discovery_20261205" / name
          for name in ("cochains.py", "filtered.py", "pipeline.py"))]
    contract = {"colours": colours, "weight": weight, "length": length,
                "kernel_manifest": frame(repository),
                "implementations": {p.name: sha256(p.read_bytes()).hexdigest() for p in files}}

    def space(g, size):
        mu = interval[g]["weight"]
        def build():
            if not 0 <= size <= sum(mu):
                return {"charge": mu, "length": size, "sectors": [], "formal": 0, "dimension": 0}
            return cochain(colours, mu, size)
        return Space(step(folder, f"cochains-{g}-{size}", contract, build))

    sources = [space(g, row["source_length"]) for g, row in enumerate(interval)]
    targets = [space(g, row["target_length"]) for g, row in enumerate(interval)]
    blocks, ranks = {}, []
    for i, dest in enumerate(targets):
        for j, src in enumerate(sources[:i+1]):
            if not src.all_words:
                continue
            order = i-j
            data = step(folder, f"Q{order}-{j}", contract, lambda: arrow(src, dest, order, colours))
            if src.basis and dest.basis:
                blocks[i,j] = unpacked(data["finite"])
                ranks.append({"source_grade": j, "target_grade": i, "rank": blocks[i,j].rank()})
    system = CorrectionSystem([len(s.basis) for s in sources], [len(t.basis) for t in targets], blocks)
    right = ([unpacked(r) for r in rhs] if rhs is not None else [fmpq_mat(n, 1) for n in system.targets])
    stages, particular, homogeneous, ok = system.solve(right)
    if ok and (system.substitute(particular) != right or any(not is_zero(r) for r in system.substitute(homogeneous))):
        raise ArithmeticError("Correction coordinates fail direct substitution")
    next_space = space(grade, length+1)
    classical = step(folder, f"outgoing-Q0-{grade}", contract,
                     lambda: arrow(targets[grade], next_space, 0, colours))
    outgoing = unpacked(classical["finite"])
    boundaries = incoming(system, grade, outgoing)
    cycles = kernel(outgoing)
    result = {"group": f"SU({colours})", "target_grade": grade, "interval": interval,
              "source_dimensions": system.sources, "target_dimensions": system.targets,
              "action_ranks": ranks, "rhs": [packed(r) for r in right], "consistent": ok,
              "stages": stages, "particular": packed(particular), "homogeneous": packed(homogeneous),
              "classical_cycles": packed(cycles), "incoming": boundaries}
    if grade == len(interval)-1:
        result["terminal_class_dimensions"] = [cycles.ncols()-b["cumulative_rank"] for b in boundaries]
    save(folder/"result.json", encoded(result))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", type=Path, required=True)
    parser.add_argument("--colours", type=int, required=True)
    parser.add_argument("--weight", nargs=5, type=int, required=True)
    parser.add_argument("--length", type=int, required=True)
    parser.add_argument("--rhs", type=Path, help="One rational column per target grade in packed matrix format")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    with (args.out/"run.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        result = run(args.repository.resolve(), args.colours, args.weight, args.length, args.out,
                     json.loads(args.rhs.read_bytes()) if args.rhs else None)
    print("incoming ranks", [r["rank"] for r in result["incoming"]], flush=True)
