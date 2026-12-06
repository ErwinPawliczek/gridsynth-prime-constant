#!/usr/bin/env python3
"""Independent enumerator of Ross-Selinger (gridsynth) candidates and primality statistics.

Ross & Selinger, arXiv:1403.2975, Algorithm 7.6. Candidates are u = v / sqrt2^k with v in Z[omega],
least denominator exponent k, u in the eps-region R_eps(theta), and u^bullet in the unit disk.
xi = 1 - u^dag u = alpha / 2^k with alpha = 2^k - v^dag v in Z[sqrt2];
n = odd part of N(alpha) = alpha * alpha^bullet (Lemma 8.4: n = 0 or n = 1 mod 8).

Coordinates: v = a + b w + c w^2 + d w^3, X = (b-d) + a sqrt2, Y = (b+d) + c sqrt2 (elements of Z[sqrt2]),
so sqrt2*Re v = X, sqrt2*Im v = Y, sqrt2*Re v^bullet = -X^bullet, sqrt2*Im v^bullet = -Y^bullet.
Constraint: X, Y have integer parts of equal parity (bijection with Z[omega]).
v divisible by sqrt2  <=>  X integer part even and a = c mod 2.

Hypothesis 8.3 baseline: P(n prime) = 2/ln n (random odd number of the same size).
Singular-series prediction: ratio -> C = 1.5552015446...

Usage: enumerate_candidates.py SEED NANGLES KMIN KMAX TARGET OUTFILE
"""
import sys, math, random, json
import gmpy2
from gmpy2 import mpfr, mpz

gmpy2.get_context().precision = 300
SQ2 = gmpy2.sqrt(mpfr(2))
LAM = 1 + SQ2  # lambda = 1 + sqrt2, lambda^bullet = -1/lambda
SMALLP = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97]


def zmul(x, y):  # Z[sqrt2] multiply, x=(m,n) means m + n sqrt2
    return (x[0] * y[0] + 2 * x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def lampow(j):
    r, base = (1, 0), ((1, 1) if j >= 0 else (-1, 1))  # lambda^-1 = sqrt2 - 1
    for _ in range(abs(j)):
        r = zmul(r, base)
    return r


def grid1d(a, b, c, d):
    """All y = m + n sqrt2 with y in [a,b], y^bullet in [c,d] (mpfr bounds). Exact enumeration."""
    if b < a or d < c:
        return []
    la, lc = b - a, d - c
    # balance the interval lengths with lambda^j:  y' = lambda^j y
    if la > 0 and lc > 0:
        j = int(gmpy2.floor(gmpy2.log(lc / la) / (2 * gmpy2.log(LAM)) + mpfr(0.5)))
    else:
        j = 0
    lj = LAM ** j
    a2, b2 = a * lj, b * lj
    # (lambda^j)^bullet = (-1/lambda)^j
    f = (-1) ** j / lj
    c2, d2 = (c * f, d * f) if f > 0 else (d * f, c * f)
    out = []
    eps = mpfr(2) ** -200
    nlo = int(gmpy2.ceil((a2 - d2) / (2 * SQ2) - eps))
    nhi = int(gmpy2.floor((b2 - c2) / (2 * SQ2) + eps))
    inv = lampow(-j)
    for n in range(nlo, nhi + 1):
        mlo = int(gmpy2.ceil(max(a2 - n * SQ2, c2 + n * SQ2) - eps))
        mhi = int(gmpy2.floor(min(b2 - n * SQ2, d2 + n * SQ2) + eps))
        for m in range(mlo, mhi + 1):
            out.append(zmul((m, n), inv))
    return out


def le_z(A, B, M):
    """exact test A + B sqrt2 <= M (integers)."""
    R = M - A  # need B sqrt2 <= R
    if B <= 0:
        return R >= 0 or 2 * B * B >= R * R
    return R >= 0 and 2 * B * B <= R * R


def candidates(theta, eps, k):
    """Yield (X, Y) for all candidates with least denominator exponent exactly k."""
    S2 = mpz(2) ** (k + 1)  # s^2, s = sqrt2^(k+1)
    s = gmpy2.sqrt(mpfr(S2))
    psi0 = -mpfr(theta) / 2
    cz, sz = gmpy2.cos(psi0), gmpy2.sin(psi0)  # z = (cz, sz)
    t = 1 - mpfr(eps) ** 2 / 2
    phi = gmpy2.acos(t)
    # X range over the arc psi in [psi0-phi, psi0+phi]
    lo_ang, hi_ang = psi0 - phi, psi0 + phi
    xs = [gmpy2.cos(lo_ang), gmpy2.cos(hi_ang)]
    pi2 = 2 * gmpy2.const_pi()
    for base in (mpfr(0), gmpy2.const_pi()):
        kk = gmpy2.ceil((lo_ang - base) / pi2)
        if base + kk * pi2 <= hi_ang:
            xs.append(gmpy2.cos(base))
    pad = mpfr(2) ** -100
    Xlo, Xhi = s * min(xs) - pad, s * max(xs) + pad
    for X in grid1d(Xlo, Xhi, -s, s):
        Xr = X[0] + X[1] * SQ2
        Xb = X[0] - X[1] * SQ2
        r2 = mpfr(S2) - Xr * Xr
        if r2 < 0:
            continue
        r = gmpy2.sqrt(r2)
        ylo, yhi = -r, r
        # half-plane cz*X + sz*Y >= t*s
        if abs(sz) > mpfr(2) ** -150:
            bound = (t * s - cz * Xr) / sz
            if sz > 0:
                ylo = max(ylo, bound)
            else:
                yhi = min(yhi, bound)
        rb2 = mpfr(S2) - Xb * Xb
        if rb2 < 0:
            continue
        rb = gmpy2.sqrt(rb2)
        for Y in grid1d(ylo - pad, yhi + pad, -rb, rb):
            if (X[0] - Y[0]) % 2:
                continue
            # exact disk tests: X^2 + Y^2 = P + Q sqrt2
            P = X[0] ** 2 + 2 * X[1] ** 2 + Y[0] ** 2 + 2 * Y[1] ** 2
            Q = 2 * (X[0] * X[1] + Y[0] * Y[1])
            if not le_z(P, Q, S2) or not le_z(P, -Q, S2):
                continue
            Yr = Y[0] + Y[1] * SQ2
            if cz * Xr + sz * Yr < t * s:
                continue
            # least denominator exponent exactly k: v not divisible by sqrt2
            if X[0] % 2 == 0 and (X[1] - Y[1]) % 2 == 0:
                continue
            yield X, Y, P, Q


def n_of(k, P, Q):
    # alpha = 2^k - (P + Q sqrt2)/2 ; P, Q even
    A, B = mpz(2) ** k - P // 2, -(Q // 2)
    N = A * A - 2 * B * B
    if N == 0:
        return 0
    v2 = gmpy2.bit_scan1(N)
    assert v2 <= 2 * k, (k, P, Q)
    return N >> v2


def run(seed, nangles, kmin, kmax, target, outfile):
    rng = random.Random(seed)
    with open(outfile, "w") as fo:
        for _ in range(nangles):
            theta = rng.uniform(0, 2 * math.pi)
            for k in range(kmin, kmax + 1):
                eps = (6 * target / (math.pi * 4.0 ** k)) ** (1 / 3)
                cnt = prim = zero = 0
                expsum = 0.0
                logsum = 0.0
                mod8bad = 0
                div = [0] * len(SMALLP)
                for X, Y, P, Q in candidates(theta, eps, k):
                    n = n_of(k, P, Q)
                    cnt += 1
                    if n == 0:
                        zero += 1
                        continue
                    if n % 8 != 1:
                        mod8bad += 1
                    if n > 1:
                        ln = float(gmpy2.log(n))
                        expsum += 2 / ln
                        logsum += ln
                    if n > 1 and gmpy2.is_prime(n, 30):
                        prim += 1
                    for i, p in enumerate(SMALLP):
                        if n % p == 0:
                            div[i] += 1
                fo.write(json.dumps(dict(theta=theta, eps=eps, k=k, cnt=cnt, zero=zero, primes=prim,
                                         exp=expsum, logsum=logsum, mod8bad=mod8bad, div=div)) + "\n")
                fo.flush()


if __name__ == "__main__":
    a = sys.argv[1:]
    run(int(a[0]), int(a[1]), int(a[2]), int(a[3]), int(a[4]), a[5])
