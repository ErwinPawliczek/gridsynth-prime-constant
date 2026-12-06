#!/usr/bin/env python3
"""Normalization check (archimedean + 2-adic part of C), independent of the Z[omega] structure.

Sample random alpha = a + b sqrt2 in Z[sqrt2] with sqrt2 not dividing alpha (a odd), from the box
0 < alpha < delta*X, 0 < alpha^bullet < X. Then n = N(alpha) = a^2 - 2 b^2 > 0 is odd.
Prediction: P(n prime) / (2 / ln n) -> 1/L(1, chi_8) = sqrt2/ln(1+sqrt2) = 1.60456 for every box shape delta.
Usage: norm_check.py SEED LOG10_X LOG10_DELTA SAMPLES
"""
import sys, math, random
import gmpy2
from gmpy2 import mpfr, mpz

gmpy2.get_context().precision = 400
seed, l10x, l10d, S = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
rng = random.Random(seed)
X = mpfr(10) ** l10x
D = mpfr(10) ** l10d
SQ2 = gmpy2.sqrt(mpfr(2))
pr = 0; ex = 0.0; cnt = 0; logs = 0.0
while cnt < S:
    al = D * X * mpfr(rng.random()); ab = X * mpfr(rng.random())
    a = mpz(gmpy2.rint((al + ab) / 2)); b = mpz(gmpy2.rint((al - ab) / (2 * SQ2)))
    if a % 2 == 0:
        continue
    if not (0 < a + b * SQ2 < D * X and 0 < a - b * SQ2 < X):
        continue
    n = a * a - 2 * b * b
    cnt += 1
    ln = float(gmpy2.log(n)); ex += 2 / ln; logs += ln
    if gmpy2.is_prime(n, 25):
        pr += 1
print(f"X=1e{l10x} delta=1e{l10d} mean log10 n={logs/cnt/math.log(10):.1f} samples={cnt} primes={pr} "
      f"ratio={pr/ex:.4f} +- {math.sqrt(pr)/ex:.4f}  (pred 1.6046)")
