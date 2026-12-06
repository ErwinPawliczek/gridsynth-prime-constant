#!/usr/bin/env python3
"""Prime rate of candidates in pygridsynth's own stream (gridsynth_stream.py output, data/stream_r2/).

Per precision: candidates, primes, ratio to the Hypothesis 8.3 baseline (sum of 2/ln n) with its 1-sigma Poisson error,
and the z-score against C.  Then the pooled ratio for n >= 1e20 and a chi-square over precisions.

Usage: python analyze_stream.py [DIR]       (default: ../data/stream_r2)
"""
import glob
import json
import math
import os
import sys

sys.path.insert(0, os.path.dirname(__file__))
from common import C_PRED

HERE = os.path.dirname(os.path.abspath(__file__))
d = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", "data", "stream_r2")
by = {}
for f in sorted(glob.glob(os.path.join(d, "e*_s*.jsonl"))):
    l10 = int(os.path.basename(f).split("_")[0][1:])
    by.setdefault(l10, []).extend(json.loads(l) for l in open(f))

print(f"{'eps':>7} {'mean log10 n':>12} {'candidates':>11} {'primes':>8} {'ratio +- 1se':>16} {'z vs C':>7}")
tot = dict(c=0, p=0, e=0.0)
pool = dict(c=0, p=0, e=0.0)
chi2 = 0.0
bad = dict(zero=0, mod8=0)
for l10 in sorted(by):
    R = by[l10]
    c = sum(r["cnt"] - r["zero"] for r in R)
    p = sum(r["primes"] for r in R)
    e = sum(r["exp"] for r in R)
    ln = sum(r["logsum"] for r in R) / c / math.log(10)
    ratio, se = p / e, math.sqrt(p) / e
    z = (ratio - C_PRED) / se
    chi2 += z * z
    bad["zero"] += sum(r["zero"] for r in R)
    bad["mod8"] += sum(r["mod8bad"] for r in R)
    print(f"1e-{l10:<4d} {ln:12.1f} {c:11d} {p:8d} {ratio:8.4f} +- {se:.4f} {z:+7.2f}")
    tot["c"] += c; tot["p"] += p; tot["e"] += e
    if ln >= 20:  # the pooled n >= 1e20 bins (precisions 1e-20 and finer, mean n >= 1e23)
        pool["c"] += c; pool["p"] += p; pool["e"] += e
print(f"\nall precisions: candidates {tot['c']:,}  primes {tot['p']:,}  ratio {tot['p'] / tot['e']:.4f} +- {math.sqrt(tot['p']) / tot['e']:.4f}")
print(f"pooled n >= 1e20 (eps <= 1e-20): candidates {pool['c']:,}  primes {pool['p']:,}  ratio {pool['p'] / pool['e']:.4f} +- {math.sqrt(pool['p']) / pool['e']:.4f}   (C = {C_PRED:.4f})")
print(f"chi-square of the {len(by)} per-precision ratios against C: {chi2:.1f} on {len(by)} d.o.f.")
print(f"candidates with n = 0: {bad['zero']};  with n not = 1 mod 8: {bad['mod8']}")
