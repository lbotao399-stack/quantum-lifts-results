"""Locations of the published paired-sector routines."""

from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ALG = HERE.parent
FOUR = ALG / "sp4_product_20261221"
FIVE = ALG / "sp_product_family_20261221"
SEVEN = ALG / "so7_window_20261221"
sys.path[:0] = [str(FOUR), str(FIVE)]
