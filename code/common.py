"""Shared constants and helpers.

C_PRED is the Euler-product constant computed by compute_constant.py (12 digits are enough for every
comparison in this repository; compute_constant.py prints 30).
"""
import math

C_PRED = 1.555201544602  # see compute_constant.py

# odd primes below 100: the primes whose divisibility of n is tracked in the enumeration data
SMALLP = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97]


def pred_div(p: int) -> float:
    """Local-density prediction for P(p | n), p an odd prime (derivation.md, section 2).

    p = 1 mod 8: two primes pi | p of Z[sqrt2], each with rho = (p-1)/p^2, independent by CRT.
    p = 7 mod 8: two primes, each with rho = (p+1)/p^2.
    p = 3, 5 mod 8: one prime of norm p^2 with rho = (p^2-1)/p^4.
    """
    r = p % 8
    if r == 1:
        return 1 - (1 - (p - 1) / p**2) ** 2
    if r == 7:
        return 1 - (1 - (p + 1) / p**2) ** 2
    return (p * p - 1) / p**4


def ratio_with_error(primes: int, expected: float):
    """Poisson estimate of (observed primes) / (primes expected under Hypothesis 8.3) and its 1-sigma error."""
    return primes / expected, math.sqrt(primes) / expected
