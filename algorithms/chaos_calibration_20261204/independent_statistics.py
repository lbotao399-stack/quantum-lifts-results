#!/usr/bin/env python3
"""Exact rational replay of intervals and statistical decisions.

This module imports neither the floating certificate code nor NumPy/SciPy.
The spectral inclusion theorem and its residual computation are reviewed
separately; this replay rechecks the entire statistics layer independently.
"""
import argparse
from fractions import Fraction
import json
from math import comb
from pathlib import Path


def verify(result):
    records=result["raw_spectra"]
    assert len(records)==256
    observed={"wigner":[],"poisson":[]}
    threshold=Fraction(23,50)
    checked_ratios=0
    for row in records:
        kind=row["reference"]
        assert row["index"]==len(observed[kind])
        values=[Fraction.from_float(float.fromhex(x)) for x in row["eigenvalues_hex"]]
        cert=row["certificate"]
        error=Fraction.from_float(cert["eigenvalue_error_bound"])
        lower=[Fraction.from_float(x) for x in cert["lower"]]
        upper=[Fraction.from_float(x) for x in cert["upper"]]
        assert len(values)==len(lower)==len(upper)==128
        for value,lo,hi in zip(values,lower,upper):
            assert lo <= value-error and value+error <= hi
        assert all(upper[i]<lower[i+1] for i in range(127))
        gap_lower=[lower[i+1]-upper[i] for i in range(127)]
        gap_upper=[upper[i+1]-lower[i] for i in range(127)]
        lo=sum((min(gap_lower[i:i+2])/max(gap_upper[i:i+2]) for i in range(126)),Fraction(0))/126
        hi=sum((min(Fraction(1),min(gap_upper[i:i+2])/max(gap_lower[i:i+2])) for i in range(126)),Fraction(0))/126
        given_lo=Fraction.from_float(row["statistic"]["mean_lower"])
        given_hi=Fraction.from_float(row["statistic"]["mean_upper"])
        assert given_lo<=lo<=hi<=given_hi
        assert given_hi-given_lo<Fraction(1,1000000)
        decision="random" if given_lo>threshold else "structured" if given_hi<threshold else "undecidable"
        assert decision==row["statistic"]["decision"]
        expected="random" if kind=="wigner" else "structured"
        observed[kind].append(decision!=expected)
        checked_ratios+=126
    assert len(observed["wigner"])==len(observed["poisson"])==128
    successes=[]
    for key,kind in [("false_positives","poisson"),("missed_random_references","wigner")]:
        count=sum(observed[kind])
        numerator=sum(comb(128,j)*19**(128-j) for j in range(count+1))
        denominator=20**128
        saved=result["exact_binomial_tests"][key]
        assert saved["errors"]==count and saved["trials"]==128
        assert int(saved["tail_numerator"])==numerator
        assert int(saved["tail_denominator"])==denominator
        accepted=40*numerator<=denominator
        assert saved["passes"]==accepted
        successes.append(accepted)
    assert result["calibration_passed"]==all(successes)
    return {"all_statistics_independently_replayed":True,
            "arithmetic":"exact rational arithmetic on stored IEEE values",
            "spectra_checked":256,"eigenvalues_checked":256*128,
            "gap_ratios_checked":checked_ratios,
            "false_positives":sum(observed["poisson"]),"misses":sum(observed["wigner"]),
            "calibration_passed":all(successes),
            "scope":"Independent interval propagation, decisions, complete denominators and exact binomial inference; eigenvector residual theorem audited separately"}


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("results",type=Path)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    answer=verify(json.loads(args.results.read_text()))
    args.out.write_text(json.dumps(answer,indent=2)+"\n")
    print(json.dumps(answer,sort_keys=True))


if __name__=="__main__":
    main()
