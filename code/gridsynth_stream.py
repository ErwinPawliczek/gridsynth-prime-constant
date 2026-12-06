#!/usr/bin/env python3
"""Capture the actual gridsynth candidate stream (pygridsynth's own grid solver) and test primality.

For each random theta and precision eps, enumerate every candidate u (pygridsynth solve_TDGP) at
denominator exponents k0 .. k0+extra, where k0 is the first level with a candidate. For each candidate with
least denominator exponent k: xi = 1 - u^dag u = alpha / 2^k, n = odd part of N(alpha).
Record primality of n and the Hypothesis 8.3 baseline 2/ln n.

Usage: pgs_stream.py SEED NANGLES LOG10_INV_EPS EXTRA_LEVELS MAXCANDS OUTFILE
"""
import sys, math, random, json
import mpmath, gmpy2
from gmpy2 import mpz
from pygridsynth.gridsynth import EpsilonRegion, UnitDisk
from pygridsynth.to_upright import to_upright_set_pair
from pygridsynth.tdgp import solve_TDGP
from pygridsynth.ring import DRootTwo

SMALLP = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97]


def n_of_xi(xi):
    """xi = alpha / sqrt2^? as DRootTwo; return odd part of the integer norm of its numerator."""
    a = xi.alpha  # ZRootTwo a + b sqrt2
    A, B = mpz(a.a), mpz(a.b)
    N = abs(A * A - 2 * B * B)
    if N == 0:
        return 0
    return N >> gmpy2.bit_scan1(N)


def run(seed, nangles, l10, extra, maxc, out):
    rng = random.Random(seed)
    eps = mpmath.mpf(10) ** (-l10)
    dps = 2 * l10 + 30
    with open(out, "w") as fo, mpmath.workdps(dps):
        for _ in range(nangles):
            theta = mpmath.mpf(rng.uniform(0, 2 * math.pi))
            er, ud = EpsilonRegion(theta, eps), UnitDisk()
            tsets = (er, ud, *to_upright_set_pair(er, ud))
            k, k0, total = 0, None, 0
            while True:
                sols = list(solve_TDGP(*tsets, k))
                rec = dict(theta=float(theta), l10=l10, k=k, cnt=0, primes=0, exp=0.0, logsum=0.0,
                           zero=0, mod8bad=0, dup=0, div=[0] * len(SMALLP))
                for z in sols:
                    if (z * z.conj).residue == 0:
                        continue
                    if z.reduce_denomexp().k != z.k:
                        rec["dup"] += 1
                        continue
                    xi = 1 - DRootTwo.fromDOmega(z.conj * z)
                    n = n_of_xi(xi)
                    rec["cnt"] += 1
                    if n == 0:
                        rec["zero"] += 1
                        continue
                    if n % 8 != 1:
                        rec["mod8bad"] += 1
                    if n > 1:
                        ln = float(gmpy2.log(n))
                        rec["exp"] += 2 / ln
                        rec["logsum"] += ln
                        if gmpy2.is_prime(n, 30):
                            rec["primes"] += 1
                    for i, p in enumerate(SMALLP):
                        if n % p == 0:
                            rec["div"][i] += 1
                if rec["cnt"] and k0 is None:
                    k0 = k
                if k0 is not None:
                    fo.write(json.dumps(rec) + "\n"); fo.flush()
                    total += rec["cnt"]
                    if k - k0 >= extra or total >= maxc:
                        break
                k += 1


if __name__ == "__main__":
    a = sys.argv[1:]
    run(int(a[0]), int(a[1]), int(a[2]), int(a[3]), int(a[4]), a[5])
