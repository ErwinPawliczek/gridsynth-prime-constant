#!/usr/bin/env python3
"""Reduce the raw per-candidate sequences (data/sequence_r3_raw.tar.gz, from gridsynth_sequence.py) to one record per
(precision, seed, angle): the index of the first accepted candidate for each success rule, and the expected index
under Hypothesis 8.3 (p = 2/ln n) and under the refined model (p = 2C/ln n), given the observed sizes ln n.

Output: data/sequence_r3/per_run.json  (used by make_figures.py for impact_1_candidates.png / impact_2_runtime.png)

Usage: python extract_per_run.py [path/to/raw_dir_or_tar.gz]
"""
import glob
import io
import json
import os
import sys
import tarfile

sys.path.insert(0, os.path.dirname(__file__))
from common import C_PRED

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "data")


def expected_stop(lnn, c):
    """E[index of first success] (1-based) if candidate i succeeds independently with probability c*2/ln n_i.
    The tail beyond the recorded stream is closed with a geometric tail at the last recorded size."""
    e, surv = 0.0, 1.0
    for x in lnn:
        e += surv
        surv *= 1 - min(1.0, 2 * c / x)
    return e + surv * (x / (2 * c))


def first(seq):
    for i, v in enumerate(seq):
        if v:
            return i + 1
    return None


def iter_records(src):
    if os.path.isdir(src):
        for f in sorted(glob.glob(os.path.join(src, "e*_s*.jsonl"))):
            with open(f) as fh:
                for line in fh:
                    yield os.path.basename(f), json.loads(line)
    else:
        with tarfile.open(src) as tf:
            for m in sorted(tf.getmembers(), key=lambda m: m.name):
                if m.isfile() and m.name.endswith(".jsonl"):
                    for line in io.TextIOWrapper(tf.extractfile(m)):
                        yield os.path.basename(m.name), json.loads(line)


def main():
    src = sys.argv[1] if len(sys.argv) > 1 else os.path.join(DATA, "sequence_r3_raw.tar.gz")
    out = []
    for fname, r in iter_records(src):
        lnn = r["lnn"]
        out.append(dict(
            f=fname, l10=r["l10"], theta=r["theta"], N=len(lnn), first=first(r["prime"]),
            firstB={k: first(r[k]) for k in ("B97", "B1e4", "B1e6")},
            p83=expected_stop(lnn, 1.0), pC=expected_stop(lnn, C_PRED),
            nprime=sum(r["prime"]), sum2ln=sum(2 / x for x in lnn), lnn0=lnn[0]))
    dst = os.path.join(DATA, "sequence_r3", "per_run.json")
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    with open(dst, "w") as fh:
        json.dump(out, fh)
    print(f"wrote {dst}: {len(out)} runs")


if __name__ == "__main__":
    main()
