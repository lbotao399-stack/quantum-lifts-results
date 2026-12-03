#!/usr/bin/env python3
"""Compatibility entry point: there is only one active score."""
from pathlib import Path
import runpy

runpy.run_path(str(Path(__file__).resolve().parent.parent / "unified" / "score.py"), run_name="__main__")
