"""Stream rational native SU(3) correction rows on an original production target frame."""
import argparse
from fractions import Fraction
from functools import lru_cache
import gzip
from hashlib import sha256
from io import BytesIO
import json
from math import gcd, lcm
from pathlib import Path
import pickle
import sys

import numpy as np


PRIME = 1000033
ACTION_SCRIPT = sha256(Path(__file__).read_bytes()).hexdigest()
SOURCE_PROJECTOR_SCRIPT = "874cdb17ad74345a9b700328988219394ef9ff73494c85a4595b72c3584f63bf"
TARGET_PROJECTOR_SCRIPT = "54fd53266e43e41174cfdced5ed6f2e2ac2bef8bb746581fb86afde34524a269"


def canonical_profile(value):
    return tuple((tuple(k), n) for k, n in value)


class ExactFrame:
    """An integral traceless lift of the frozen evaluations, with the original exterior slots."""

    def __init__(self, modular, multiplication):
        self.width = modular.ncols
        self.points = modular.P
        self.k = modular.k
        self.table = multiplication
        self.letters = {}
        for letter, (degree, values) in modular.L.items():
            lifted = values.astype(object)
            lifted[..., 2, 2] = -lifted[..., 0, 0] - lifted[..., 1, 1]
            self.letters[letter] = degree, lifted
        self.half = lru_cache(maxsize=480)(self.half_word)
        self.trace = lru_cache(maxsize=1200)(self.trace_word)

    def multiply(self, left, right, operation, tensor_slots):
        i, a = left
        j, b = right
        if not i or not j:
            return i+j, operation(a, b)
        u, v, sign, starts = self.table(self.k, i, j)
        values = operation(a[:, u], b[:, v])
        values *= sign.reshape((1, -1) + (1,)*tensor_slots)
        return i+j, np.add.reduceat(values, starts, axis=1)

    def half_word(self, word):
        if len(word) == 1:
            return self.letters[word[0]]
        return self.multiply(self.half(word[:-1]), self.letters[word[-1]], np.matmul, 2)

    def trace_word(self, word):
        if len(word) == 1:
            return self.letters[word[0]][0], np.zeros(self.letters[word[0]][1].shape[:2], dtype=object)
        cut = len(word)//2
        def contract(a, b):
            return (a*b.swapaxes(-1, -2)).sum(axis=(-1, -2))
        return self.multiply(self.half(word[:cut]), self.half(word[cut:]), contract, 0)

    def evaluate(self, expression):
        denominator = lcm(*(Fraction(c).denominator for c in expression.values()))
        total = np.zeros(self.width, dtype=object)
        for word, coefficient in expression.items():
            value = self.trace(word[0])
            for trace in word[1:]:
                value = self.multiply(value, self.trace(trace), np.multiply, 0)
            total += int(coefficient*denominator)*value[1].reshape(-1)
        nums = [int(x) for x in total]
        common = gcd(denominator, *nums)
        return [denominator//common, [x//common for x in nums]]


def setup(package, order, target, project_target=False):
    runtime = package/"runtime/work/sp3-native.nosync"
    sys.path.insert(0, str(runtime))
    import sp_environment
    import su3_correction_map_v2 as first_map
    import su3_second_correction_map_v1 as second_map
    import su_quantum_integer_v1 as quantum
    import su_trace_adapter_v1 as algebra
    from g2_full_classical_screen_v1 import sector
    from sp_full_profiles import profile
    from fortuity.hwcoh.evalg import table

    names = ["su3_correction_profiles_v1"] if order == 1 else [
        "su3_second_correction_profiles_v1", "su3_second_quantum_profiles_v1"]
    plans = [json.loads((runtime/(name+".json")).read_bytes()) for name in names]
    principal = plans[0]
    native = (first_map.target_frame(principal["targets"][target]) if order == 1
              else second_map.target_frame(principal, target))[0]
    target_profile = canonical_profile(principal["targets"][target]["profile"])
    @lru_cache(maxsize=65536)
    def degree_profile(word):
        return profile(tuple(letter for trace in word for letter in trace))
    def build(word, plan, kind):
        is_first_source = kind in ("first", "second_Q1")
        mu = tuple(plan["source_mu"] if kind == "second_Q1" else plan["mu"])
        original = algebra.parity_project({word:1}, -1)
        if not project_target:
            original = algebra.projection.project(original,sector(mu, 9 if is_first_source else 8))
        image = quantum.act(original, 1, 3) if kind == "second_Q1" else algebra.differential(original)
        restricted = {w:c for w,c in image.items() if degree_profile(w) == target_profile}
        if project_target and restricted:
            restricted = algebra.projection.project(restricted,sector(tuple(principal["mu"]),10 if order == 1 else 9))
        return restricted
    return plans, ExactFrame(native, table), build


def npy_digest(array):
    stream = BytesIO()
    np.save(stream, array, allow_pickle=False)
    return sha256(stream.getvalue()).hexdigest()


def assemble(package, reference, order, target, folder, chunk_size, selected_kind=None, selected_source=None,
             project_target=False):
    if chunk_size < 1:
        raise ValueError("A chunk must contain at least one row")
    folder.mkdir(parents=True, exist_ok=True)
    manifest = json.loads((package/"SOURCE_MANIFEST.json").read_bytes())
    plans, frame, build = setup(package, order, target, project_target)
    baseline = json.loads(reference.read_bytes())
    controls = next(t for t in baseline["targets"] if (t["equation"], t["target"]) == (order, target))
    kinds = ["first"] if order == 1 else ["second_Q0", "second_Q1"]
    for kind, plan in zip(kinds, plans):
        if selected_kind and selected_kind != kind:
            continue
        for source in plan["sources"]:
            i = source["index"]
            if target not in source["targets"] or (selected_source is not None and i != selected_source):
                continue
            path = ((package/"second_basis/shard0"/f"sources{i:02}") if kind == "second_Q0"
                    else (package/"first_basis"/f"profile{i:02}"))/"independent_seeds.pkl"
            raw = path.read_bytes()
            source_pin = sha256(raw).hexdigest()
            if source_pin != manifest[path.relative_to(package).as_posix()]:
                raise ArithmeticError("The native source recipes changed")
            recipes = pickle.loads(raw)
            n = len(recipes)
            if n != source["dimension"]:
                raise ValueError("Incomplete source basis")
            contract = {"order": order, "target": target, "kind": kind, "source": i, "source_sha256": source_pin,
                        "width": frame.width, "script": ACTION_SCRIPT,
                        "project_target": project_target}
            header = BytesIO()
            np.lib.format.write_array_header_1_0(header, {"descr":"<u4", "fortran_order":False, "shape":(n,frame.width)})
            digest = sha256(header.getvalue())
            dest = folder/f"e{order}_t{target:02}_{kind}_{i:02}"
            dest.mkdir(exist_ok=True)
            for start in range(0, n, chunk_size):
                stop = min(n, start+chunk_size)
                check = {**contract, "first": start, "stop": stop}
                out = dest/f"{start:05}-{stop:05}.json.gz"
                if out.exists():
                    saved = json.loads(gzip.decompress(out.read_bytes()))
                    old = saved["inputs"].copy()
                    version = old.pop("script")
                    contract_fields = {k:v for k,v in check.items() if k != "script"}
                    if version == SOURCE_PROJECTOR_SCRIPT:
                        if "project_target" in old:
                            raise ValueError("Unexpected projection option on a source-projected checkpoint")
                        old["project_target"] = False
                    if version not in (ACTION_SCRIPT, SOURCE_PROJECTOR_SCRIPT, TARGET_PROJECTOR_SCRIPT) or old != contract_fields:
                        raise ValueError("Incompatible native row checkpoint")
                    rows = saved["rows"]
                else:
                    rows = [frame.evaluate(build(word, plan, kind)) for word in recipes[start:stop]]
                    encoded = json.dumps({"inputs": check, "rows": rows}, separators=(",", ":")).encode()
                    temp = out.with_suffix(".writing")
                    temp.write_bytes(gzip.compress(encoded, compresslevel=3, mtime=0))
                    temp.replace(out)
                if len(rows) != stop-start or any(len(num) != frame.width or den < 1 for den, num in rows):
                    raise ArithmeticError("Incomplete rational row")
                for den,num in rows:
                    inv = pow(den, -1, PRIME)
                    digest.update(np.asarray([(x%PRIME)*inv % PRIME for x in num],dtype="<u4").tobytes())
                if start % (4*chunk_size) == 0:
                    print(kind, i, start, n, flush=True)
            reference_pin = next(d for k, s, t, nr, nc, d in controls["matrices"]
                                 if (k, s, t, nr, nc) == (kind, i, target, n, frame.width))
            if digest.hexdigest() != reference_pin:
                raise ArithmeticError(f"The rational action differs from the production block {kind} {i} {target}")
            (dest/"verified.json").write_text(json.dumps({**contract, "rows": n,
                "production_npy_sha256": reference_pin}, indent=2)+"\n")
            print("verified", order, target, kind, i, n, frame.width, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--package", type=Path, required=True)
    p.add_argument("--reference", type=Path, required=True)
    p.add_argument("--order", type=int, choices=(1,2), required=True)
    p.add_argument("--target", type=int, required=True)
    p.add_argument("--folder", type=Path, required=True)
    p.add_argument("--chunk", type=int, default=8)
    p.add_argument("--kind", choices=("first", "second_Q0", "second_Q1"))
    p.add_argument("--source", type=int)
    p.add_argument("--project-target", action="store_true",
                   help="Apply the same extremal projector after isolating the native target profile")
    a = p.parse_args()
    assemble(a.package.resolve(), a.reference, a.order, a.target, a.folder, a.chunk, a.kind, a.source,
             a.project_target)
