#!/usr/bin/env python3
"""Numerical verification of every formula used in derivation.md.

Each check prints PASS/FAIL; the exit code is non-zero if any check fails.

 1. Local densities by exhaustive counting.  For odd p, run over ALL v in Z[omega]/p (p^4 residues),
    form alpha = 2^k - v^dag v = A + B sqrt2 and count how often p | N(alpha) = A^2 - 2 B^2.
    Compare with the closed-form prediction (exactly, as rational numbers), for several k.
 2. Splitting facts (2 a square mod p?  -1 a square?) behind the three residue classes mod 8.
 3. Algebra: the local factor S_p = prod_{pi|p}(1-rho_pi)/(1-1/p) equals (1-chi_8(p)/p) * (Hooley-type factor)
    exactly (rational arithmetic), for all odd primes p < 20000.
 4. 1/L(1,chi_8) = sqrt2/ln(1+sqrt2) (class-number formula) and the (conditionally convergent) partial products.
 5. Hooley shape over Q for comparison: prod_{p>2} (1 + chi_{-4}(p)/(p(p-1))).
 6. Size of n versus the bound n <= 4^k used in Prop. 8.8 (from the gridsynth-stream data).
"""
import glob
import json
import math
import os
import sys
from fractions import Fraction

import numpy as np
import mpmath as mp

sys.path.insert(0, os.path.dirname(__file__))
from common import pred_div
from compute_constant import small_primes, CHARS, method_B

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "data")
FAILS = []


def check(name, ok, detail=""):
    print(("PASS  " if ok else "FAIL  ") + name + (("   " + detail) if detail else ""))
    if not ok:
        FAILS.append(name)


# ------------------------------------------------------------------ 1
def polymul_mod(a, b, p):
    """Multiply polynomials in omega (omega^4 = -1), coefficient arrays of shape (4, N)."""
    out = [np.zeros_like(a[0]) for _ in range(4)]
    for i in range(4):
        for j in range(4):
            k = i + j
            sign = 1
            if k >= 4:
                k -= 4
                sign = -1
            out[k] = out[k] + sign * a[i] * b[j]
    return [o % p for o in out]


def count_divisible(p, k):
    r = np.arange(p, dtype=np.int64)
    a, b, c, d = [x.ravel() for x in np.meshgrid(r, r, r, r, indexing="ij")]
    v = [a, b, c, d]
    # conjugate: omega -> omega^-1 = -omega^3; so omega^j -> omega^-j = -omega^(4-j) (j=1,2,3)
    vb = [a, (-d) % p, (-c) % p, (-b) % p]
    e = polymul_mod(v, vb, p)  # v^dag v = e0 + e1 w + e2 w^2 + e3 w^3 ;  must equal e0 + e1*sqrt2
    assert not e[2].any() and ((e[1] + e[3]) % p == 0).all(), "v^dag v is not in Z[sqrt2]"
    A = (pow(2, k, p) - e[0]) % p
    B = (-e[1]) % p
    N = (A * A - 2 * B * B) % p
    return int((N == 0).sum()), p**4


def exact_pred(p):
    r = p % 8
    if r == 1:
        rho = Fraction(p - 1, p * p)
        return 1 - (1 - rho) ** 2
    if r == 7:
        rho = Fraction(p + 1, p * p)
        return 1 - (1 - rho) ** 2
    return Fraction(p * p - 1, p**4)


print("1. exhaustive local densities, P(p | N(2^k - v^dag v)) over all v mod p")
for p in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41):
    for k in (1, 4, 7, 20):
        cnt, tot = count_divisible(p, k)
        ok = Fraction(cnt, tot) == exact_pred(p)
        if not ok or k == 1:
            check(f"p={p:2d} (mod 8 = {p % 8}) k={k:2d}", ok,
                  f"count/p^4 = {cnt}/{tot} = {cnt / tot:.6f}   predicted {float(exact_pred(p)):.6f}   naive 1/p = {1 / p:.6f}")
        elif not ok:
            pass
    # k-independence is part of the check above (all four k are tested; only failures and k=1 are printed)

# ------------------------------------------------------------------ 2
print("\n2. splitting behaviour behind the three residue classes (primes < 5000)")
ok2 = True
for p in small_primes(5000):
    if p == 2:
        continue
    two_sq = pow(2, (p - 1) // 2, p) == 1
    m1_sq = pow(p - 1, (p - 1) // 2, p) == 1
    r = p % 8
    if r == 1 and not (two_sq and m1_sq):
        ok2 = False
    if r == 7 and not (two_sq and not m1_sq):
        ok2 = False
    if r in (3, 5) and two_sq:
        ok2 = False  # (-1 is automatically a square in F_{p^2}: x^2 = -1 has a root since p^2 = 1 mod 4)
check("p=1(8): 2 and -1 squares mod p;  p=7(8): 2 square, -1 not;  p=+-3(8): 2 not a square", ok2)

# ------------------------------------------------------------------ 3
print("\n3. exact algebra of the local factor (all odd primes < 20000)")
ok3 = True
for p in small_primes(20000):
    if p == 2:
        continue
    r = p % 8
    chi8 = 1 if r in (1, 7) else -1
    if r == 1:
        rho, q, chis, mult = Fraction(p - 1, p * p), p, [1, 1], 2
    elif r == 7:
        rho, q, chis, mult = Fraction(p + 1, p * p), p, [-1, -1], 2
    else:
        rho, q, chis, mult = Fraction(p * p - 1, p**4), p * p, [1], 1
    S = (1 - rho) ** mult / (1 - Fraction(1, p))
    hooley = Fraction(1)
    for ch in chis:
        hooley *= 1 + Fraction(ch, q * (q - 1))
    ours = {1: (1 + Fraction(1, p * (p - 1))) ** 2, 7: (1 - Fraction(1, p * (p - 1))) ** 2}.get(r, 1 + Fraction(1, p**4 - p**2))
    if S != (1 - Fraction(chi8, p)) * ours or ours != hooley:
        ok3 = False
        print("   mismatch at p =", p)
check("S_p = (1 - chi_8(p)/p) * (stated factor)  and  stated factor = prod_{pi|p} (1 + chi(pi)/(q(q-1)))", ok3)

# ------------------------------------------------------------------ 4
print("\n4. the 1/L(1,chi_8) normalization")
mp.mp.dps = 30
L1 = mp.dirichlet(1, [0, 1, 0, -1, 0, -1, 0, 1])  # chi_8(n): n=1,7 -> +1; n=3,5 -> -1
target = mp.log(1 + mp.sqrt(2)) / mp.sqrt(2)
check("L(1,chi_8) = ln(1+sqrt2)/sqrt2 (class number formula, h=1, R=ln(1+sqrt2), D=8)", abs(L1 - target) < mp.mpf(10) ** -25,
      f"mpmath L(1,chi_8) = {mp.nstr(L1, 20)}")
pref = float(mp.sqrt(2) / mp.log(1 + mp.sqrt(2)))
primes = [p for p in small_primes(10**7) if p > 2]
prod = 1.0
marks = {10**3, 10**5, 10**7}
parts = {}
for p in primes:
    prod *= 1 - (1 if p % 8 in (1, 7) else -1) / p
    if p in marks or p == primes[-1]:
        parts[p] = prod
print("   partial products of prod_{p odd}(1 - chi_8(p)/p) (conditionally convergent, slow):",
      {k: round(v, 5) for k, v in parts.items()}, f"  target {pref:.5f}")
check("partial product to 1e7 within 1e-3 of sqrt2/ln(1+sqrt2)", abs(prod - pref) < 1e-3)

# ------------------------------------------------------------------ 5
print("\n5. Hooley shape over Q, for comparison")
lp = 0.0
for p in primes:
    x = 1.0 / (p * (p - 1))
    lp += math.log1p(x if p % 4 == 1 else -x)
print(f"   prod_{{3<=p<=1e7}} (1 + chi_-4(p)/(p(p-1))) = {math.exp(lp):.10f}   (the classical constant for N = p + x^2 + y^2, sans the factor pi and the p | N terms)")
_C, _ = method_B(1000, 20)
mp.mp.dps = 30
print(f"   over Z[sqrt2] (this repo, C / (sqrt2/ln(1+sqrt2)))          = {mp.nstr(_C / (mp.sqrt(2) / mp.log(1 + mp.sqrt(2))), 12)}   (compute_constant.py)")

# ------------------------------------------------------------------ 6
print("\n6. actual size of n versus the bound n <= 4^k used in Prop. 8.8 (r2 gridsynth stream)")
for l10 in (10, 20, 40, 60):
    rows = []
    for f in glob.glob(os.path.join(DATA, "stream_r2", f"e{l10}_s*.jsonl")):
        rows += [json.loads(x) for x in open(f)]
    cnt = sum(r["cnt"] - r["zero"] for r in rows)
    mean_ln_n = sum(r["logsum"] for r in rows) / cnt
    mean_ln_4k = sum((r["cnt"] - r["zero"]) * r["k"] * math.log(4) for r in rows) / cnt
    print(f"   eps = 1e-{l10:<3d}: mean ln n = {mean_ln_n:7.1f}   mean ln 4^k = {mean_ln_4k:7.1f}   ratio ln 4^k / ln n = {mean_ln_4k / mean_ln_n:.2f}")

print("\n" + ("ALL CHECKS PASSED" if not FAILS else "FAILED: " + "; ".join(FAILS)))
sys.exit(1 if FAILS else 0)
