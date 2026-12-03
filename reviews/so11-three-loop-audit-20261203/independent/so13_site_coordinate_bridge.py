#!/usr/bin/env python3
"""Record the complete Cartan site-zero/Gram-pivot conversion for SO13."""
from pathlib import Path
import argparse
import json
import sys

HERE = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--source-dir', type=Path, required=True)
parser.add_argument('--out', type=Path, required=True)
args = parser.parse_args()
SOURCE = args.source_dir.resolve()
sys.path.insert(0, str(SOURCE))
from orthogonal_glueball_cartan_basis import matrix
from orthogonal_glueball_second_pair import S
from rank_four_lowered_replay import terminal
from terminal_commutators import words

basis = words((5, 5, 2, 2, 2))
change = matrix(7)
column = [str(change[i, 0]) for i in range(change.nrows())]
assert len(column) == 257
assert column[0] == '30720'
assert all(value == '0' for value in column[1:])
assert len(basis[0]) == 8
assert 30720 == 120 * 2 ** 8
assert S == ((0, 1, ()), (1, 0, ()))
assert terminal((S,) * 7)[0] == -1
result = {'passed': True,
          'source_pin': '9a554a6dbf1792b4f3d552cd24bf1fc6aaaee6e9',
          'all_rows_checked': 257,
          'site_zero_column': column,
          'nonzero_entry_row': 0,
          'nonzero_entry_value': '30720',
          'dot_gamma_pivot': 'AB.AB.AB.AB.AB.CC.DD.EE',
          'dot_gamma_pivot_trace_factor': 256,
          'site_zero_over_dot_gamma_pivot': 120,
          'operational_target_trace_order': '-+',
          'operational_target_terminal_sign_power7': -1,
          'corrected_dual_bridge': 'zeta_Dot = -1/4 * (second_Codex - site_zero/320)',
          'remaining_bridge_input': '../so13_fresh/dual_bridge_complete_scores.json'}
args.out.write_text(json.dumps(result, indent=2) + '\n')
print(json.dumps({key: value for key, value in result.items() if key != 'site_zero_column'}, indent=2))
