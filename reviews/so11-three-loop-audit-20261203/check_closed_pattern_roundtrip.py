"""Reproduce and check the one-line JSON relation-pattern compatibility fix.

The frozen calculation remains unchanged. The corrected source is compiled
only into a separate in-memory module, and the entire affected saved row is
reconstructed from its Pfaffian recipe.
"""

import argparse
import gzip
import hashlib
import importlib
import json
from pathlib import Path
import sys
import types


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path, required=True,
                        help="Pinned algorithms/dual_singlets_20261118 directory")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    source_dir = args.source_dir.resolve()
    sys.path.insert(0, str(source_dir))
    original = importlib.import_module("orthogonal_glueball_second_sources")
    path = source_dir / "orthogonal_glueball_second_sources.py"
    source = path.read_text()
    before = "self.closed=spec['pattern']==('closed',)"
    after = "self.closed=tuple(spec['pattern'])==('closed',)"
    assert source.count(before) == 1
    corrected_source = source.replace(before, after)
    fixed = types.ModuleType("so11_relation_json_fixed")
    fixed.__file__ = str(path)
    exec(compile(corrected_source, str(path) + " (one-line JSON fix)", "exec"), fixed.__dict__)
    case_path = source_dir / "orthogonal_glueballs/so11_j36/second.json.gz"
    case = json.loads(gzip.decompress(case_path.read_bytes()))["cases"]["11"]
    row = case["rows"][55]
    assert row["spec"]["pattern"] == ["closed"]
    assert original.Relation(6, row["spec"]).closed is False
    assert fixed.Relation(6, row["spec"]).closed is True
    unpatched = original.evaluate((row["spec"], case["dual"]["scores"], 11, 6))
    repaired = fixed.evaluate((row["spec"], case["dual"]["scores"], 11, 6))
    assert unpatched != row
    assert repaired == row
    assert all(x == "0" for x in unpatched["cartan"])
    assert sum(x != "0" for x in repaired["cartan"]) == 87
    assert repaired["second_score"] == "0"
    unchanged = []
    for index in (1, 9, 18):
        spec = case["rows"][index]["spec"]
        assert original.Relation(6, spec).closed is False
        assert fixed.Relation(6, spec).closed is False
        unchanged.append(index)
    result = {"passed": True, "affected_saved_row_zero_based": 55,
              "unpatched_closed": False, "fixed_closed": True,
              "commuting_coordinates_compared": len(row["cartan"]),
              "unpatched_nonzero_coordinates": 0, "fixed_nonzero_coordinates": 87,
              "fixed_first_three_coordinates": repaired["cartan"][:3],
              "fixed_second_pairing": repaired["second_score"],
              "fixed_row_exactly_matches_saved_tuple_generated_row": True,
              "three_loop_selected_rows_unchanged": unchanged,
              "original_source_sha256": hashlib.sha256(source.encode()).hexdigest(),
              "patched_source_sha256": hashlib.sha256(corrected_source.encode()).hexdigest(),
              "scope": "JSON replay compatibility; no change to the selected three-loop chain or its coefficient."}
    args.out.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
