#!/usr/bin/env python3
"""Cross-check the solvability rule used by gridsynth_sequence.py against pygridsynth's own Diophantine solver.

Rule (Ross-Selinger Thm 6.2): t^dag t = xi is solvable iff every prime of Z[sqrt2] lying over p = 7 mod 8
divides alpha to an even power.  For each candidate whose n is fully factored by trial division to 10^6 (so the rule
is decidable), compare the rule with pygridsynth.diophantine.diophantine_dyadic (a randomized solver).
Disagreements where the rule says "solvable" but the solver fails are retried with other seeds.

Usage: python validate_solvability_rule.py      (a few minutes)
"""
import os
import random
import sys

import gmpy2
import mpmath
from gmpy2 import mpz

sys.path.insert(0, os.path.dirname(__file__))
from gridsynth_sequence import classify, EpsilonRegion, UnitDisk, to_upright_set_pair, solve_TDGP, DRootTwo, PRIMORIAL
from pygridsynth.diophantine import diophantine_dyadic, Result

rng = random.Random(7)
stats = {}
with mpmath.workdps(60):
    for a in range(6):
        th = mpmath.mpf(rng.uniform(0, 6.28))
        er, ud = EpsilonRegion(th, mpmath.mpf("1e-10")), UnitDisk()
        ts = (er, ud, *to_upright_set_pair(er, ud))
        for k in range(50, 58):
            for z in solve_TDGP(*ts, k):
                if (z * z.conj).residue == 0 or z.reduce_denomexp().k != z.k:
                    continue
                xi = 1 - DRootTwo.fromDOmega(z.conj * z)
                A, B = mpz(xi.alpha.a), mpz(xi.alpha.b)
                N = abs(A * A - 2 * B * B)
                if N == 0:
                    continue
                n = N >> gmpy2.bit_scan1(N)
                if n == 1:
                    continue
                c = classify(A, B, n)
                # fully factored at 1e6? (n <= ~1e13, so a cofactor <= 1e13 is 1 or prime)
                m = n
                g = gmpy2.gcd(m, PRIMORIAL["B1e6"])
                while g > 1:
                    m //= g
                    g = gmpy2.gcd(m, g)
                if not (m == 1 or gmpy2.is_prime(m)):
                    continue
                w = diophantine_dyadic(xi, seed=1)
                ok = not isinstance(w, Result)
                if ok:  # verify the solution
                    assert DRootTwo.fromDOmega(w.conj * w) == xi
                key = (c["B1e6"], ok)  # (our rule says solvable, pygridsynth solved it)
                stats[key] = stats.get(key, 0) + 1
                if c["B1e6"] and not ok:
                    retries = [diophantine_dyadic(xi, seed=s) for s in range(2, 7)]
                    print("first-try disagreement n =", n, "- retries solved:", sum(not isinstance(x, Result) for x in retries), "of 5")
print("(rule says solvable, pygridsynth solved it): count", stats)
