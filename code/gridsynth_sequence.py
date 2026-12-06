#!/usr/bin/env python3
"""Per-candidate sequence of the real gridsynth stream (pygridsynth solve_TDGP order), for
(a) the independence test of Hypothesis 8.3 (autocorrelation / run lengths of prime flags), and
(b) end-to-end candidate counts: walk the stream in gridsynth order and stop at the first candidate
    that a given variant of step 2(b)-(c) would accept.

Success rules (exact solvability rule of Ross-Selinger Thm 6.2: t^dag t = xi is solvable iff every prime
of Z[sqrt2] that is inert in Z[omega] -- i.e. lies over p = 7 mod 8 -- divides alpha to an even power):
  prime : n prime                                   (the variant analysed in Prop. 8.8)
  B97   : n = s*m, s 97-smooth, m = 1 or a prime (= 1 mod 8), solvable
  B1e4  : same with smoothness bound 10^4
  B1e6  : same with smoothness bound 10^6
Output: one JSON line per angle with lists in enumeration order.
Usage: gridsynth_sequence.py SEED NANGLES LOG10_INV_EPS MINCANDS OUTFILE
"""
import sys, math, random, json
import mpmath, gmpy2
from gmpy2 import mpz
from pygridsynth.gridsynth import EpsilonRegion, UnitDisk
from pygridsynth.to_upright import to_upright_set_pair
from pygridsynth.tdgp import solve_TDGP
from pygridsynth.ring import DRootTwo


def primes_upto(n):
    s = bytearray([1]) * (n + 1); s[0:2] = b"\0\0"
    for i in range(2, int(n**.5) + 1):
        if s[i]:
            s[i*i::i] = bytearray(len(range(i*i, n + 1, i)))
    return [i for i in range(3, n + 1) if s[i]]


PR = primes_upto(10**6)
BOUNDS = {"B97": 97, "B1e4": 10**4, "B1e6": 10**6}
PRIMORIAL = {name: math.prod(mpz(p) for p in PR if p <= B) for name, B in BOUNDS.items()}
P7 = [p for p in PR if p % 8 == 7]
# sqrt(2) mod p^J for p = 7 mod 8 (Hensel lift), J = 8
J = 8
SQ2 = {}
for p in P7:
    r = int(gmpy2.powmod(2, (p + 1) // 4, p))  # p = 7 mod 8 => p = 3 mod 4
    assert r * r % p == 2
    pk = p
    for _ in range(J - 1):
        pk2 = pk * p
        # Newton step r <- r - (r^2-2)/(2r) mod pk2
        r = (r - (r * r - 2) * int(gmpy2.invert(2 * r, pk2))) % pk2
        pk = pk2
    SQ2[p] = (r, pk)


def v_pi(A, B, p):
    """valuations of alpha = A + B sqrt2 at the two primes over p = 7 mod 8."""
    r, pk = SQ2[p]
    out = []
    for rr in (r, -r):
        x = (A + B * rr) % pk
        v = 0
        while x % p == 0 and v < J:
            x //= p; v += 1
        out.append(v)
    return out


def solvable_smooth(A, B, s, bound):
    """s = smooth part of n; check every p = 7 mod 8 (p <= bound) has even valuation at both primes."""
    for p in P7:
        if p > bound:
            break
        if s % p == 0:
            va, vb = v_pi(A, B, p)
            if va % 2 or vb % 2:
                return False
    return True


def classify(A, B, n):
    res = {"prime": int(gmpy2.is_prime(n, 30))}
    for name, bound in BOUNDS.items():
        m = n
        g = gmpy2.gcd(m, PRIMORIAL[name])
        while g > 1:
            m //= g
            g = gmpy2.gcd(m, g)
        s = n // m
        ok = (m == 1 or (m % 8 == 1 and gmpy2.is_prime(m, 30))) and solvable_smooth(A, B, s, bound)
        res[name] = int(ok)
    return res


def run(seed, nangles, l10, mincands, out):
    rng = random.Random(seed)
    eps = mpmath.mpf(10) ** (-l10)
    with open(out, "w") as fo, mpmath.workdps(2 * l10 + 30):
        for _ in range(nangles):
            theta = mpmath.mpf(rng.uniform(0, 2 * math.pi))
            er, ud = EpsilonRegion(theta, eps), UnitDisk()
            tsets = (er, ud, *to_upright_set_pair(er, ud))
            rec = {"theta": float(theta), "l10": l10, "k": [], "lnn": [], "prime": [], "B97": [], "B1e4": [], "B1e6": []}
            k, k0 = 0, None
            while True:
                for z in solve_TDGP(*tsets, k):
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
                    rec["k"].append(k); rec["lnn"].append(round(float(gmpy2.log(n)), 4))
                    for key in ("prime", "B97", "B1e4", "B1e6"):
                        rec[key].append(c[key])
                    if k0 is None:
                        k0 = k
                if k0 is not None and (len(rec["k"]) >= mincands or k - k0 >= 7):
                    break
                k += 1
            fo.write(json.dumps(rec) + "\n"); fo.flush()


if __name__ == "__main__":
    a = sys.argv[1:]
    run(int(a[0]), int(a[1]), int(a[2]), int(a[3]), a[4])
