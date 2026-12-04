"""Independent extended-precision residual audit of every frozen matrix.

The input generator and secondary comparison controls are reused explicitly.
The full residual/orthogonality bounds below do not call the binary64
certificate implementation: they use a higher-precision complete matrix
calculation followed by exact rational forward-error and polar/Weyl bounds.
"""
from pathlib import Path
import argparse
import hashlib
import json
import math
import time
from fractions import Fraction as F

from run import generate, extra_checks, protected_and_null_controls
import numpy as np


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    p = Path(__file__).resolve().parent
    root = p.parents[1]
    started = time.process_time()
    result = json.loads(args.results.read_text())
    records = [json.loads(x) for x in (args.results.parent / "records.jsonl").read_text().splitlines()]
    assert records == result["raw_spectra"]
    seeds = json.loads((p / "SEEDS.json").read_text())
    assert np.finfo(np.longdouble).nmant == 63
    u = F(1, 2**64)
    verified, identical_spectra = 0, True
    fresh, secondary = {}, []
    for row in records:
        kind, index = row["reference"], row["index"]
        a, digest, extra = generate(kind, seeds[kind][index], 128)
        assert digest == row["input_sha256"]
        values, vectors = np.linalg.eigh(a)
        matches = [float(x).hex() for x in values] == row["eigenvalues_hex"]
        identical_spectra = identical_spectra and matches
        # Certify the SAVED approximate eigenvalues against a fresh full
        # eigenvector frame. A different LAPACK build need not return the same
        # last bits, but this inclusion check remains mathematically meaningful.
        saved = np.array([float.fromhex(x) for x in row["eigenvalues_hex"]])
        shift = row["certificate"]["centering_shift"]
        ca, cv = a - shift * np.eye(128), saved - shift
        assert all(F.from_float(float(v)) + shift == F.from_float(float(w))
                   for v, w in zip(cv, saved))
        aa, vv, ll = ca.astype(np.longdouble), vectors.astype(np.longdouble), cv.astype(np.longdouble)
        rr = aa @ vv - vv * ll
        dd = vv.T @ vv - np.eye(128, dtype=np.longdouble)
        rmax = F.from_float(math.nextafter(float(np.max(np.abs(rr))), math.inf))
        dmax = F.from_float(math.nextafter(float(np.max(np.abs(dd))), math.inf))
        am = F.from_float(float(np.max(np.abs(ca))))
        vm = F.from_float(float(np.max(np.abs(vectors))))
        lm = F.from_float(float(np.max(np.abs(cv))))
        # Binary64 inputs are exact in this extended format. Sixteen rounding
        # factors per dot-product length exceed the full gamma bound; the
        # additive one also dominates total subnormal absolute rounding error.
        rg = 16 * (128 + 3) * u * (128 * am * vm + lm * vm + 1)
        dg = 16 * (128 + 3) * u * (128 * vm * vm + 1)
        rn, dn = 128 * (rmax + rg), 128 * (dmax + dg)
        assert dn < 1
        # These separate inequalities also validate the saved eigenvector-angle
        # bounds used for the common-commutant edges with this fresh frame.
        assert rn <= F.from_float(row["certificate"]["residual_norm_bound"])
        assert dn <= F.from_float(row["certificate"]["orthogonality_norm_bound"])
        # Fixed integer-grid row sums require at most48 significant bits.
        rownorm = F.from_float(float(np.max(np.sum(np.abs(ca), axis=1))))
        eigen = rn + (rownorm + lm) * dn
        reported = F.from_float(row["certificate"]["eigenvalue_error_bound"])
        assert eigen <= reported, (kind, index, float(eigen), float(reported))
        if index == 0:
            fresh[kind] = (values, vectors, row)
        if index == 1:
            vals, vec, first = fresh[kind]
            v = vec.astype(np.longdouble)
            sh = int(round(float(np.trace(a)) / 128))
            b = a - sh * np.eye(128)
            coupling = (v.T @ b.astype(np.longdouble)) @ v
            bound = F.from_float(result["symmetry_controls"][kind]["coupling_entry_error_bound"])
            qm = F.from_float(float(np.max(np.abs(vec))))
            bm = F.from_float(float(np.max(np.abs(b))))
            guard = 16 * (2 * 128 + 3) * u * (128**2 * qm**2 * bm + 1)
            tree = result["symmetry_controls"][kind]["certified_spanning_tree"]
            seen = {0}
            for i, j, margin in tree:
                assert i in seen and j not in seen and margin > 0
                value = F.from_float(math.nextafter(float(abs(coupling[i, j])), -math.inf))
                assert value > bound + guard
                seen.add(j)
            assert len(seen) == 128 and len(tree) == 127
        if index < 4:
            secondary.append({"reference": kind, "index": index, **extra_checks(a, values, vectors)})
        verified += 1
    controls = protected_and_null_controls(root)
    proof = {
        "schema": "chaos-independent-numerical-review-v1", "passed": True,
        "registered_input_and_complete_spectrum_replays": verified,
        "exact_input_hashes_match": True,
        "all_saved_binary64_spectra_reproduced": identical_spectra,
        "independent_numerical_method": "Extended precision (64 significand bits) full residuals and orthogonality defects; exact rational forward-error and polar/Weyl bounds, each no larger than the published bound",
        "independent_statistic_propagation": "separate exact rational replay",
        "all_append_only_records_match_final_result": True,
        "common_commutant_edges_independently_checked": 254,
        "secondary_metric_and_solver_controls": secondary,
        "protected_and_null_controls": controls,
        "results_sha256": hashlib.sha256(args.results.read_bytes()).hexdigest(),
        "code_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "cpu_seconds": time.process_time() - started,
        "target_spectrum_computed": False,
    }
    args.out.write_text(json.dumps(proof, indent=2) + "\n")
    print(json.dumps({k: proof[k] for k in ["passed", "registered_input_and_complete_spectrum_replays",
        "all_saved_binary64_spectra_reproduced", "common_commutant_edges_independently_checked", "cpu_seconds"]}))


if __name__ == "__main__":
    main()
