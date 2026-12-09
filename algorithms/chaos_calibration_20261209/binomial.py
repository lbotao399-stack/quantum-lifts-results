"""Exact lower-tail tests; this module generates no reference samples."""
from fractions import Fraction
import hashlib
import sys

if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)


def lower_tail_numerator(trials, errors, probability_denominator):
    if not (0 <= errors <= trials and probability_denominator >= 2):
        raise ValueError("Invalid exact binomial parameters")
    complement = probability_denominator - 1
    term = complement ** trials
    total = term
    for count in range(1, errors + 1):
        numerator = term * (trials - count + 1)
        denominator = count * complement
        term, remainder = divmod(numerator, denominator)
        if remainder:
            raise ArithmeticError("The exact binomial recurrence is not integral")
        total += term
    return total


def exact_test(trials, errors, probability_denominator):
    numerator = lower_tail_numerator(trials, errors, probability_denominator)
    denominator = probability_denominator ** trials
    return {
        "trials": trials, "errors": errors,
        "boundary_error_probability": [1, probability_denominator],
        "one_sided_alpha": [1, 40],
        "tail_numerator": str(numerator), "tail_denominator": str(denominator),
        "passes": 40 * numerator <= denominator,
    }


def exact_probability(trials, errors, probability_denominator):
    return Fraction(lower_tail_numerator(trials, errors, probability_denominator),
                    probability_denominator ** trials)


def full_seed_domain_check(trials, errors, probability_denominator):
    """Keep the original full uniform-seed claim despite disjoint sampling.

    Conditioning on exclusion of 256 old seeds changes one error probability
    by at most 256/(2**256-256). Product coupling bounds the lower-tail change
    for all trials by trials times that quantity. No SHA256 randomness theorem
    or measured value on an excluded seed is used.
    """
    numerator = lower_tail_numerator(trials, errors, probability_denominator)
    denominator = probability_denominator ** trials
    allowed = 2 ** 256 - 256
    correction_numerator = trials * 256
    return {
        "excluded_seed_count": 256,
        "allowed_seed_count": str(allowed),
        "lower_tail_coupling_correction": [str(correction_numerator), str(allowed)],
        "passes_with_domain_correction":
            40 * (numerator * allowed + correction_numerator * denominator) <= denominator * allowed,
    }


def integer_digest(integer):
    return hashlib.sha256(str(integer).encode("ascii")).hexdigest()
