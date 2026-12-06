#!/usr/bin/env python3
"""Independence test and end-to-end candidate counts from the per-candidate sequences written by gridsynth_sequence.py.

Usage: python analyze_sequence.py [RAW_DIR_or_tar.gz] [OUT.json]
  defaults: ../data/sequence_r3_raw.tar.gz  ->  prints the tables; writes ../data/sequence_r3/analysis.json
"""
import io, json, glob, math, os, sys, random, tarfile
sys.path.insert(0, os.path.dirname(__file__))
from common import C_PRED as C
HERE = os.path.dirname(os.path.abspath(__file__))
SRC = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", "data", "sequence_r3_raw.tar.gz")
OUT = sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, "..", "data", "sequence_r3", "analysis.json")
RS_TABLE1 = {10: 3.0, 20: 7.0, 30: 7.0, 40: 11.7, 50: 20.3, 60: 16.0, 70: 20.9, 80: 27.2, 90: 22.2,
             100: 31.2, 200: 62.3, 500: 170.4, 1000: 270.4, 2000: 556.7}
runs = {}
if os.path.isdir(SRC):
    for f in sorted(glob.glob(os.path.join(SRC, "e*_s*.jsonl"))):
        for l in open(f):
            r = json.loads(l)
            runs.setdefault(r["l10"], []).append(r)
else:
    with tarfile.open(SRC) as tf:
        for m in sorted(tf.getmembers(), key=lambda m: m.name):
            if m.isfile() and m.name.endswith(".jsonl"):
                for l in io.TextIOWrapper(tf.extractfile(m)):
                    r = json.loads(l)
                    runs.setdefault(r["l10"], []).append(r)


def expected_stop(lnn, c):
    """E[index of first success] (1-based) if candidate i succeeds independently w.p. c*2/ln n_i."""
    e, surv = 0.0, 1.0
    for x in lnn:
        e += surv
        surv *= 1 - min(1.0, 2 * c / x)
    return e + surv * (x / (2 * c))  # tail beyond the recorded stream: geometric at the last size


def first(seq):
    for i, v in enumerate(seq):
        if v:
            return i + 1
    return None


out = {"end2end": {}, "indep": {}}
print("END-TO-END: candidates tried per run (mean ± s.e. over angles)")
print(f"{'eps':>8} {'runs':>4} {'ln n':>6} | {'prime-only meas':>16} {'pred Hyp8.3':>11} {'pred C':>8} | {'B97':>10} {'B1e4':>10} {'B1e6':>10} | {'RS Table1':>9}")
for l10 in sorted(runs):
    R = runs[l10]
    row = {}
    for key in ("prime", "B97", "B1e4", "B1e6"):
        v = [first(r[key]) for r in R]
        v = [x for x in v if x is not None]
        m = sum(v) / len(v); se = (sum((x - m) ** 2 for x in v) / (len(v) - 1)) ** .5 / len(v) ** .5
        row[key] = (m, se, len(v), len(R))
    p83 = sum(expected_stop(r["lnn"], 1.0) for r in R) / len(R)
    pC = sum(expected_stop(r["lnn"], C) for r in R) / len(R)
    lnn = sum(sum(r["lnn"][:50]) / len(r["lnn"][:50]) for r in R) / len(R)
    row["pred83"], row["predC"], row["lnn"] = p83, pC, lnn
    out["end2end"][l10] = row
    f = lambda k: f"{row[k][0]:6.1f}±{row[k][1]:4.1f}"
    print(f"1e-{l10:<5} {len(R):4d} {lnn:6.0f} | {f('prime'):>16} {p83:11.1f} {pC:8.1f} | {f('B97'):>10} {f('B1e4'):>10} {f('B1e6'):>10} | {RS_TABLE1.get(l10, float('nan')):9.1f}")

print("\nINDEPENDENCE of prime flags along the gridsynth enumeration order")
rng = random.Random(1)
for l10 in sorted(runs):
    R = runs[l10]
    num = {L: 0.0 for L in range(1, 11)}; den = 0.0; npts = 0
    pp = pn = np_ = nn = 0
    gaps = []
    for r in R:
        I = r["prime"]; p = [2 * C / x for x in r["lnn"]]
        res = [a - b for a, b in zip(I, p)]
        den += sum(x * x for x in res); npts += len(res)
        for L in num:
            num[L] += sum(res[i] * res[i + L] for i in range(len(res) - L))
        for a, b in zip(I, I[1:]):
            if a and b: pp += 1
            elif a and not b: pn += 1
            elif not a and b: np_ += 1
            else: nn += 1
        idx = [i for i, v in enumerate(I) if v]
        gaps += [b - a for a, b in zip(idx, idx[1:])]
    ac = {L: num[L] / den for L in num}
    se = 1 / math.sqrt(npts)
    p_prime = (pp + np_) / (pp + pn + np_ + nn)
    p_after_prime = pp / (pp + pn)
    mg = sum(gaps) / len(gaps); vg = sum((g - mg) ** 2 for g in gaps) / (len(gaps) - 1)
    # geometric: var = (1-q)/q^2 with mean 1/q  ->  var/mean^2 ~ 1 - 1/mean
    out["indep"][l10] = dict(ac=ac, se=se, n=npts, p_prime=p_prime, p_after_prime=p_after_prime,
                             pp=pp, pn=pn, gap_mean=mg, gap_cv2=vg / mg**2, gap_cv2_geom=1 - 1 / mg, ngaps=len(gaps))
    acs = " ".join(f"{ac[L]:+.3f}" for L in (1, 2, 3, 5, 10))
    print(f"1e-{l10:<5} N={npts:7d} autocorr lags 1,2,3,5,10: {acs}  (±{se:.3f})  "
          f"P(prime|prev prime)/P(prime) = {p_after_prime/p_prime:.3f} ± {math.sqrt(pp)/(pp+pn)/p_prime:.3f}  "
          f"gap CV² {vg/mg**2:.3f} vs geometric {1-1/mg:.3f} (n={len(gaps)})")
json.dump(out, open(OUT, "w"), indent=1)
