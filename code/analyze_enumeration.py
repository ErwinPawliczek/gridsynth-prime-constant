#!/usr/bin/env python3
"""Aggregate enumerate_candidates.py output (data/enumeration_r1.jsonl): prime rate vs the Hypothesis 8.3 baseline
in bins of the denominator exponent k, and per-prime divisibility vs the local-density prediction.

Usage: python analyze_enumeration.py [FILE ...]        (default: ../data/enumeration_r1.jsonl)
"""
import glob
import json
import math
import os
import sys

sys.path.insert(0, os.path.dirname(__file__))
from common import C_PRED, SMALLP, pred_div

HERE = os.path.dirname(os.path.abspath(__file__))
files = sys.argv[1:] or [os.path.join(HERE, "..", "data", "enumeration_r1.jsonl")]
rows = [json.loads(l) for f in files for l in open(f)]
bins = {}
for r in rows:
    bins.setdefault((r["k"] - 12) // 8, []).append(r)
print(f"{'k range':>9} {'ln n avg':>9} {'cands':>10} {'primes':>9} {'expected(8.3)':>13} {'ratio':>7} {'+-1se':>6}")
T = dict(cnt=0, primes=0, exp=0.0, mod8bad=0, zero=0)
div = [0] * len(SMALLP)
for b in sorted(bins):
    R = bins[b]
    cnt = sum(r["cnt"] - r["zero"] for r in R)
    pr = sum(r["primes"] for r in R)
    ex = sum(r["exp"] for r in R)
    ln = sum(r["logsum"] for r in R) / max(cnt, 1)
    ks = (min(r["k"] for r in R), max(r["k"] for r in R))
    print(f"{ks[0]:>4}-{ks[1]:<4} {ln:9.1f} {cnt:10d} {pr:9d} {ex:13.1f} {pr / ex:7.4f} {math.sqrt(pr) / ex:6.4f}")
    T["cnt"] += cnt
    T["primes"] += pr
    T["exp"] += ex
    T["mod8bad"] += sum(r["mod8bad"] for r in R)
    T["zero"] += sum(r["zero"] for r in R)
    for r in R:
        for i, d in enumerate(r["div"]):
            div[i] += d
print(f"TOTAL candidates {T['cnt']}  primes {T['primes']}  ratio {T['primes'] / T['exp']:.4f} +- {math.sqrt(T['primes']) / T['exp']:.4f}"
      f"   (prediction C = {C_PRED:.4f}); n=0: {T['zero']}, n not 1 mod 8: {T['mod8bad']}")

# pooled over k >= 28 (the regime quoted in the README)
R = [r for r in rows if r["k"] >= 28]
pr = sum(r["primes"] for r in R)
ex = sum(r["exp"] for r in R)
cnt = sum(r["cnt"] - r["zero"] for r in R)
print(f"pooled k >= 28: candidates {cnt}  primes {pr}  ratio {pr / ex:.3f} +- {math.sqrt(pr) / ex:.3f}")

print("\nper-prime divisibility P(p | n): observed vs predicted (z-score)")
N = T["cnt"]
for p, d in zip(SMALLP, div):
    q = pred_div(p)
    z = (d / N - q) / math.sqrt(q * (1 - q) / N)
    print(f"p={p:3d} (mod 8 = {p % 8}) obs {d / N:.6f} pred {q:.6f}  naive 1/p {1 / p:.6f}  z={z:+.2f}")
