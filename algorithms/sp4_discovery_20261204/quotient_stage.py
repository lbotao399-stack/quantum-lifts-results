#!/usr/bin/env python3
"""Complete registered quotient, with lossless staged matrix storage."""
import argparse
from pathlib import Path

from coordinate_quotient import run_stage


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--formal-workdir', type=Path, required=True)
    parser.add_argument('--frame-workdir', type=Path, required=True)
    args = parser.parse_args()
    run_stage(args.formal_workdir, args.frame_workdir)
