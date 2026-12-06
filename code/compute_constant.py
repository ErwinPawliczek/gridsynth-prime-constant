#!/usr/bin/env python3
"""Compute Erwin's constant

    C = sqrt2/ln(1+sqrt2)
        * prod_{p = 1 mod 8} (1 + 1/(p(p-1)))^2
        * prod_{p = 7 mod 8} (1 - 1/(p(p-1)))^2
        * prod_{p = +-3 mod 8} (1 + 1/(p^4 - p^2))

to 12+ digits, two independent ways:

 A. brute force: segmented sieve + float64 sum of logs, truncated at several cutoffs P
    (shows how the truncated product converges);
 B. high precision (default 30 digits): explicit product over p <= P0 and an *analytic tail*.
    The tail  sum_{p>P0} f_{p mod 8}(p)  is expanded in powers p^-j and each prime sum over a residue
    class mod 8 is written with the Dirichlet characters mod 8 and the prime-zeta identity
        P(s, chi) = sum_p chi(p) p^-s = sum_{m>=1} mu(m)/m * log L(m s, chi^m).
    No sieving beyond P0 is needed, and the result does not depend on P0 (we print several).

Usage:
    python compute_constant.py                 # A up to 1e8, B with 30 digits
    python compute_constant.py --sieve-max 1e9 # reproduces the 1e9 cutoff of the original run (needs ~1 GB RAM)
    python compute_constant.py --digits 50
"""
import argparse
import math
from fractions import Fraction

import numpy as np
import mpmath as mp


# ---------------------------------------------------------------- A: sieve
def primes_segments(limit: int, seg: int = 10**7):
    """Yield arrays of odd primes in consecutive segments up to `limit` (inclusive)."""
    base = int(math.isqrt(limit)) + 1
    s = np.ones(base + 1, dtype=bool)
    s[:2] = False
    for i in range(2, int(math.isqrt(base)) + 1):
        if s[i]:
            s[i * i :: i] = False
    small = np.nonzero(s)[0]
    lo = 3
    while lo <= limit:
        hi = min(lo + seg, limit + 1)
        blk = np.ones(hi - lo, dtype=bool)
        for q in small:
            if q * q >= hi:
                break
            start = max(q * q, ((lo + q - 1) // q) * q)
            blk[start - lo :: q] = False
        blk[(np.arange(lo, hi) % 2) == 0] = False
        yield np.nonzero(blk)[0].astype(np.int64) + lo
        lo = hi


def log_terms(P: np.ndarray) -> np.ndarray:
    """log of the Euler factor at each odd prime (float64), as in the formula above."""
    x = P.astype(np.float64)
    r = P % 8
    t = np.zeros_like(x)
    m1, m7, m35 = r == 1, r == 7, (r == 3) | (r == 5)
    t[m1] = 2 * np.log1p(1 / (x[m1] * (x[m1] - 1)))
    t[m7] = 2 * np.log1p(-1 / (x[m7] * (x[m7] - 1)))
    t[m35] = np.log1p(1 / (x[m35] ** 4 - x[m35] ** 2))
    return t


PREFACTOR_F = math.sqrt(2) / math.log(1 + math.sqrt(2))


def method_A(sieve_max: int):
    cuts = [c for c in (10**3, 10**4, 10**5, 10**6, 10**7, 10**8, 10**9) if c <= sieve_max]
    if sieve_max not in cuts:
        cuts.append(sieve_max)
    acc, out, ci = 0.0, [], 0
    for P in primes_segments(sieve_max):
        while ci < len(cuts) and P.size and P[-1] >= cuts[ci]:
            # include only the part of this segment up to the cutoff
            cut_sum = acc + float(np.sum(log_terms(P[P <= cuts[ci]])))
            out.append((cuts[ci], PREFACTOR_F * math.exp(cut_sum)))
            ci += 1
        acc += float(np.sum(log_terms(P)))
    while ci < len(cuts):  # cutoffs beyond the last prime (e.g. exact limit)
        out.append((cuts[ci], PREFACTOR_F * math.exp(acc)))
        ci += 1
    return out


# ---------------------------------------------------------------- B: analytic tail
def series_log1p(sign: int, kind: str, J: int):
    """Taylor coefficients (Fractions, index j = power of x = 1/p) of
        kind 'a':  mult * log(1 + sign * x^2/(1-x))      (p = +-1 mod 8, mult = 2)
        kind 'b':  log(1 + x^4/(1-x^2))                  (p = +-3 mod 8)
    """
    def mul(a, b):
        c = [Fraction(0)] * (J + 1)
        for i, ai in enumerate(a):
            if ai:
                for j, bj in enumerate(b):
                    if i + j > J:
                        break
                    c[i + j] += ai * bj
        return c

    if kind == "a":
        u = [Fraction(0)] * (J + 1)
        for j in range(2, J + 1):
            u[j] = Fraction(sign)  # x^2/(1-x) = x^2 + x^3 + ...
        mult = 2
    else:
        u = [Fraction(0)] * (J + 1)
        for j in range(4, J + 1, 2):
            u[j] = Fraction(1)  # x^4/(1-x^2) = x^4 + x^6 + ...
        mult = 1
    res = [Fraction(0)] * (J + 1)
    pw = [Fraction(1)] + [Fraction(0)] * J
    for n in range(1, J + 1):
        pw = mul(pw, u)
        if not any(pw):
            break
        coeff = Fraction((-1) ** (n + 1), n)
        for j in range(J + 1):
            res[j] += coeff * pw[j]
    return [mult * c for c in res]


CHARS = {  # values on residues 1,3,5,7 mod 8
    "chi0": (1, 1, 1, 1),   # principal character mod 8 (odd primes only)
    "chi-4": (1, -1, 1, -1),
    "chi8": (1, -1, -1, 1),
    "chi-8": (1, 1, -1, -1),
}
RES_IDX = {1: 0, 3: 1, 5: 2, 7: 3}


def small_primes(n):
    s = bytearray([1]) * (n + 1)
    s[:2] = b"\0\0"
    for i in range(2, int(n**0.5) + 1):
        if s[i]:
            s[i * i :: i] = bytearray(len(range(i * i, n + 1, i)))
    return [i for i in range(2, n + 1) if s[i]]


def mobius_list(M):
    mu = [1] * (M + 1)
    isp = [True] * (M + 1)
    for p in range(2, M + 1):
        if isp[p]:
            for k in range(p, M + 1, p):
                if k > p:
                    isp[k] = False
                mu[k] *= -1
            for k in range(p * p, M + 1, p * p):
                mu[k] = 0
    return mu


def chi_dirichlet_list(name):
    v = CHARS[name]
    # mpmath.dirichlet wants chi(0..7); 0 on even residues
    lst = [0] * 8
    for r, i in RES_IDX.items():
        lst[r] = v[i]
    return lst


def prime_sum_char(s, name, mu, M):
    """P(s, chi) = sum over *odd* primes p of chi(p) p^-s, for a real character chi mod 8.

    Mobius inversion of  log L(s, chi) = sum_k (1/k) P(k s, chi^k)  gives
        P(s, chi) = sum_m mu(m)/m * log L(m s, chi^m),
    and for a real character chi^m = chi (m odd) or the principal character (m even).
    """
    tot = mp.mpf(0)
    for m in range(1, M + 1):
        if mu[m] == 0:
            continue
        ms = m * s
        if name == "chi0" or m % 2 == 0:
            L = mp.zeta(ms) * (1 - mp.mpf(2) ** (-ms))
        else:
            L = mp.dirichlet(ms, chi_dirichlet_list(name))
        tot += mp.mpf(mu[m]) / m * mp.log(L)
    return tot


def method_B(P0: int, digits: int):
    mp.mp.dps = digits + 15
    # Number of series terms: need P0^-J < 10^-(digits+10)
    J = int(math.ceil((digits + 12) / math.log10(P0))) + 2
    coef = {
        1: series_log1p(+1, "a", J),
        7: series_log1p(-1, "a", J),
        3: series_log1p(0, "b", J),
        5: series_log1p(0, "b", J),
    }
    sp = [p for p in small_primes(P0) if p > 2]
    # explicit part
    S = mp.mpf(0)
    for p in sp:
        pp = mp.mpf(p)
        r = p % 8
        if r == 1:
            S += 2 * mp.log1p(1 / (pp * (pp - 1)))
        elif r == 7:
            S += 2 * mp.log1p(-1 / (pp * (pp - 1)))
        else:
            S += mp.log1p(1 / (pp**4 - pp**2))
    # analytic tail: sum_{r} sum_{j>=2} coef[r][j] * tail_r(j)
    Mmax = int(math.ceil((digits + 20) / (2 * math.log10(3)))) + 5  # m-range for prime zeta with s >= 2
    mu = mobius_list(Mmax)
    tail = mp.mpf(0)
    for j in range(2, J + 1):
        T = {}
        for name, vals in CHARS.items():
            Pfull = prime_sum_char(j, name, mu, Mmax)
            expl = sum(mp.mpf(vals[RES_IDX[p % 8]]) * mp.mpf(p) ** (-j) for p in sp)
            T[name] = Pfull - expl
        for r in (1, 3, 5, 7):
            c = coef[r][j]
            if c == 0:
                continue
            ti = RES_IDX[r]
            tail_r = sum(mp.mpf(CHARS[n][ti]) * T[n] for n in CHARS) / 4
            tail += mp.mpf(c.numerator) / c.denominator * tail_r
    pref = mp.sqrt(2) / mp.log(1 + mp.sqrt(2))
    C = pref * mp.exp(S + tail)
    return C, J


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sieve-max", type=float, default=1e8)
    ap.add_argument("--digits", type=int, default=30)
    a = ap.parse_args()

    print("prefactor sqrt2/ln(1+sqrt2) = 1/L(1,chi_8) =", f"{PREFACTOR_F:.15f}")

    # B first (it is the reference value for the error column of A)
    vals = []
    Bout = []
    for P0 in (100, 1000):
        C, J = method_B(P0, a.digits)
        vals.append(C)
        Bout.append((P0, J, C))
    Cref = vals[-1]

    print("\nA. truncated Euler product (float64 sieve); error = A - B:")
    for P, c in method_A(int(a.sieve_max)):
        print(f"   primes <= {P:>11,d}   C = {c:.12f}   error {c - float(Cref):+.2e}")

    print(f"\nB. analytic-tail evaluation, {a.digits} digits (independent of the sieve):")
    for P0, J, C in Bout:
        print(f"   P0 = {P0:<5d} ({J} series terms)  C = {mp.nstr(C, a.digits)}")
    print("   agreement between the two P0:", mp.nstr(abs(vals[0] - vals[1]), 3))
    mp.mp.dps = a.digits + 15
    print(f"\nC = {mp.nstr(Cref, a.digits)}")
    pref = mp.sqrt(2) / mp.log(1 + mp.sqrt(2))
    print(f"C / (sqrt2/ln(1+sqrt2)) = {mp.nstr(Cref / pref, 20)}   (the Hooley-type product over Z[sqrt2])")
    print(f"1/C = {mp.nstr(1 / Cref, 12)}   (predicted candidates tried vs Hypothesis 8.3)")


if __name__ == "__main__":
    main()
