"""Native paths and highest weights for the four adjacent length slices."""

from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
ALG = ROOT.parent
for packet in (
    "su3_independent_prime_20261118/runtime/work/sp3-native.nosync",
    "symplectic_family_20261204/native_inputs",
    "sp4_discovery_20261204",
    "sp4_incoming_20261204",
    "sp4_incoming_completion_20261205",
    "native_solver_20261204",
):
    sys.path.insert(0, str(ALG / packet))
W = ((0, 0, 8, 3, 3), (1, 1, 7, 2, 2), (2, 2, 6, 1, 1), (3, 3, 5, 0, 0))
PRIME = 1000003
