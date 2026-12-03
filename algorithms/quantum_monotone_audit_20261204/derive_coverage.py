#!/usr/bin/env python3
"""Reproduce conditional quantum-fortuity deductions from frozen census inputs.

This is exact arithmetic on published counts plus explicitly stated theorem
premises. It does not regenerate any physical differential/product matrix.
"""
from __future__ import annotations
import hashlib
import json
import re
from pathlib import Path

from numeric.audit_numeric import read_census, read_sdual, source_receipts

ROOT = Path(__file__).resolve().parent
INPUTS = ROOT / "numeric" / "inputs"


def tex_integer(cell):
    match = re.fullmatch(r"\$(\d+)\$", cell.strip())
    if not match:
        raise ValueError("Expected one literal integer cell: " + cell)
    return int(match.group(1))


def supplement_rows():
    path = INPUTS / "supplement_sosp_excerpt.tex"
    text = path.read_text()
    current = None
    rows = {}
    for line in text.splitlines():
        if "\\multicolumn" in line and "SO(7)" in line:
            current = "SO7/Sp3"
        elif "\\multicolumn" in line and "SO(9)" in line:
            current = "SO9/Sp4"
        elif re.match(r"\$\d+\$ &", line):
            cells = [cell.strip() for cell in line.rstrip("\\").split("&")]
            if len(cells) != 8 or current is None:
                raise ValueError("Unrecognized supplement row")
            j = tex_integer(cells[0])
            rows[(current, j)] = {
                "j": j, "sumh_A": tex_integer(cells[1]),
                "sumh_B": tex_integer(cells[2]),
                "hmis": tex_integer(cells[3]),
                "sumE2_A": tex_integer(cells[5]),
                "sumE2_B": tex_integer(cells[5]),
                "E2mis": tex_integer(cells[6]),
                "source_kind": "literal frozen supplement excerpt",
            }
    assert len(rows) == 8
    return rows


def main():
    sources = source_receipts()
    census = {(row["group"], row["j"]): row for row in read_census()}
    extra = supplement_rows()
    raw = {
        "SO7/Sp3": read_sdual("data/sdual_SO7_Sp3.txt"),
        "SO9/Sp4": read_sdual("data/sdual_SO9_Sp4.txt"),
    }
    comparisons = []
    for pair, rows in raw.items():
        combined = {row["j"]: dict(row, source_kind="frozen machine comparison") for row in rows}
        for (candidate_pair, j), supplement_row in extra.items():
            if candidate_pair != pair:
                continue
            if j in combined:
                for key in ("sumh_A", "sumh_B", "hmis", "sumE2_A", "sumE2_B", "E2mis"):
                    assert combined[j][key] == supplement_row[key], (pair, j, key)
            else:
                combined[j] = supplement_row
        group_a, group_b = pair.split("/")
        for j, row in sorted(combined.items()):
            a, b = census[group_a, j], census[group_b, j]
            assert a["complete_level"] and b["complete_level"]
            losses = [row["sumh_A"] - row["sumE2_A"], row["sumh_B"] - row["sumE2_B"]]
            assert all(loss >= 0 and loss % 2 == 0 for loss in losses)
            ranks = [loss // 2 for loss in losses]
            classical_f = [a["f"], b["f"]]
            assert ranks == classical_f, (pair, j, ranks, classical_f)
            assert row["sumE2_A"] == row["sumE2_B"] and row["E2mis"] == 0
            comparisons.append({
                "pair": pair, "j": j,
                "classical_h": [row["sumh_A"], row["sumh_B"]],
                "classical_f": classical_f, "d1_rank": ranks,
                "quantum_h_conditional": [row["sumE2_A"], row["sumE2_B"]],
                "quantum_f_conditional": [0, 0],
                "source_kind": row["source_kind"],
                "status": "conditional exhaustion theorem, not new native quantum ranks",
            })

    sp24 = census["Sp3", 24]
    assert sp24["complete_level"] and sp24["stable_range_sectors"] == 0
    assert sp24["h_computed"] == 7408 and sp24["f"] == 1
    assert sp24["fortuitous_hits"] == ["(5,2,2,1,1)Y9:h1:f1"]
    exceptional = {
        "group": "Sp3", "j": 24, "completed_sectors": 81,
        "classical_h": 7408, "classical_f": 1,
        "ordinary_monotones": 7408 - 1,
        "extra_class": "(5,2,2;1,1)_9",
        "input_relation": "[P]=-112*hbar*[Fhat]",
        "quantum_h_conditional": 7408,
        "quantum_monotone_dimension_conditional": 7408,
        "quantum_f_conditional": 0,
        "status": "all E1 classes have closed lifts under named input hypotheses",
        "SO7_full_level_inferred": False,
        "SO7_old_census_completed_sectors": census["SO7", 24]["sectors_done"],
        "SO7_old_census_total_sectors": census["SO7", 24]["sectors_total"],
    }
    threshold = []
    for group in ("SO3", "Sp1"):
        row = census[group, 24]
        assert row["complete_level"] and row["f"] == 1
        assert row["fortuitous_hits"] == ["(4,4,4,0,0)Y7:h1:f1"]
        threshold.append({
            "group": group, "j": 24,
            "input": "known regular closed completion of O0 at (4,4,4;0,0)_7",
            "quantum_f_lower_bound_by_zero_jet_projection": 1,
            "quantum_f_upper_bound_by_classical_f": 1,
            "quantum_f_conditional": 1,
            "status": "analytic deduction; no new SU2/SO3/Sp1 scan",
        })
    zero_f = {}
    for (group, j), row in sorted(census.items()):
        if row["complete_level"] and row["f"] == 0:
            zero_f.setdefault(group, []).append(j)
    iso_rank2 = []
    for j in range(20, 24):
        a, b = census["SO5", j], census["Sp2", j]
        assert a["complete_level"] and b["complete_level"] and a["f"] == b["f"]
        iso_rank2.append({
            "j": j, "groups": ["SO5", "Sp2"],
            "quantum_f_equal_by_Lie_algebra_product_identification": True,
            "quantum_f_value": None,
            "common_quantum_f_bounds": [0, a["f"]],
            "missing_input": "complete saturated quantum-product image",
        })
    excerpt_bytes = (INPUTS / "supplement_sosp_excerpt.tex").read_bytes()
    result = {
        "pinned_repository_commit": "c29c78dfa0dcb580f7572b0162c7ca2e2578fb83",
        "kind": "conditional theorem deductions and exact published-table arithmetic",
        "counting_unit": "highest-weight multiplicity, not full representation-weighted states",
        "premises_not_recomputed": [
            "The archived complete classical h/f and d1 ranks are correct; historical modular certification is not promoted.",
            "Classical monotones in the N4 trace construction are generated by the stated protected graviton classes.",
            "The fixed all-order protected quantum product gives closed completions of these products.",
            "Fixed levels include all differential sources and targets; the finite grading bounds give convergence.",
            "For Sp3 j24: the archived exact P/Fhat relation, regular closure and identification of the unique classical fortuitous class.",
            "For SO3/Sp1 j24: the existing threshold completion and the protected-product spacetime-degree selection rule.",
        ],
        "sources": sources,
        "supplement_excerpt": {
            "sha256": hashlib.sha256(excerpt_bytes).hexdigest(),
            "source": json.loads((INPUTS / "supplement_sosp_excerpt_source.json").read_text()),
        },
        "low_level_comparisons": comparisons,
        "Sp3_full_j24_deduction": exceptional,
        "zero_jet_threshold_deductions": threshold,
        "complete_classical_zero_f_levels_implying_quantum_zero_f": zero_f,
        "SO5_Sp2_nonzero_classical_f_window": iso_rank2,
        "all_known_SO_Sp_quantum_product_quotients_matched": False,
        "unresolved_scopes": [
            "SO7/Sp3 j23: no complete saved j23 quantum/product comparison in audited sources.",
            "Full SO7 j24 and its complete counterpart to Sp3=7408.",
            "SO9/Sp4 j23 and the full SO9 j24 counterpart.",
            "SO11/Sp5 full per-charge totals including stable sectors; above j24 the ordinary census is partial.",
            "Complete high-level SO11/Sp5 and SO13/Sp6 quantum product quotients; a specified d3 chain is insufficient.",
            "Full-jet Sp3/SO7 j28 product quotient; classical omega and restricted BMN data are insufficient.",
        ],
        "no_new_native_cochain_or_product_rank_calculation": True,
    }
    (ROOT / "coverage.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({
        "compared_low_level_rows": len(comparisons),
        "conditional_quantum_f_mismatches": 0,
        "Sp3_j24": exceptional,
        "zero_jet_threshold_quantum_f": [row["quantum_f_conditional"] for row in threshold],
        "all_known_pairs_fully_matched": False,
    }, indent=2))


if __name__ == "__main__":
    main()

