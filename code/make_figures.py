#!/usr/bin/env python3
"""Regenerate every figure in figures/ from the data in data/.

  img1_ratio.png            prime rate of candidates relative to Hypothesis 8.3, vs size of n   (data/enumeration_r1.jsonl, data/stream_r2/)
  img2_divisibility.png     P(p | n) for odd p < 100: observed vs local-density formula vs naive 1/p  (data/enumeration_r1.jsonl)
  impact_1_candidates.png   candidates tried per synthesis: measured vs Hypothesis 8.3 vs refined       (data/sequence_r3/per_run.json)
  impact_2_runtime.png      pooled ratio + share of pygridsynth runtime spent in number theory           (data/runtime_profile/)

Also rewrites data/impact_numbers.json (numbers quoted in the README).
Usage: python make_figures.py
"""
import collections
import glob
import json
import math
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.ticker import FixedFormatter, FixedLocator, NullLocator

sys.path.insert(0, os.path.dirname(__file__))
from common import C_PRED as C, SMALLP, pred_div

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "data")
FIG = os.path.join(HERE, "..", "figures")
os.makedirs(FIG, exist_ok=True)

BLUE, ORANGE, AQUA, INK, INK2, GRID = "#257de0", "#f47230", "#00b894", "#1f1f1f", "#6b6b6b", "#e6e6e6"


def style():
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11, "axes.edgecolor": INK2,
                         "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2})


# ---------------------------------------------------------------- load data
rows = [json.loads(l) for l in open(os.path.join(DATA, "enumeration_r1.jsonl"))]
r2 = {}
for f in sorted(glob.glob(os.path.join(DATA, "stream_r2", "e*_s*.jsonl"))):
    l10 = int(os.path.basename(f).split("_")[0][1:])
    r2.setdefault(l10, []).extend(json.loads(l) for l in open(f))

x2, y2, e2 = [], [], []
for l10 in sorted(r2):
    R = r2[l10]
    cnt = sum(r["cnt"] - r["zero"] for r in R)
    pr = sum(r["primes"] for r in R)
    ex = sum(r["exp"] for r in R)
    x2.append(sum(r["logsum"] for r in R) / cnt / math.log(10))
    y2.append(pr / ex)
    e2.append(math.sqrt(pr) / ex)
N2 = sum(r["cnt"] - r["zero"] for R in r2.values() for r in R)
N1 = sum(r["cnt"] - r["zero"] for r in rows)

bins = {}
for r in rows:
    bins.setdefault((r["k"] - 12) // 4, []).append(r)
xs, ys, es = [], [], []
for b in sorted(bins):
    R = bins[b]
    cnt = sum(r["cnt"] - r["zero"] for r in R)
    pr = sum(r["primes"] for r in R)
    ex = sum(r["exp"] for r in R)
    if pr < 300:
        continue
    xs.append(sum(r["logsum"] for r in R) / cnt / math.log(10))
    ys.append(pr / ex)
    es.append(math.sqrt(pr) / ex)
div = [0] * len(SMALLP)
for r in rows:
    for i, d in enumerate(r["div"]):
        div[i] += d


def fig_ratio():
    style()
    fig, a = plt.subplots(figsize=(7.4, 5.2))
    a.grid(color=GRID, lw=0.8)
    a.set_axisbelow(True)
    for s in ("top", "right"):
        a.spines[s].set_visible(False)
    a.axhline(1.0, color=INK2, lw=1.5, ls=(0, (4, 3)))
    a.text(4, 1.03, "Ross–Selinger Hypothesis 8.3 (ratio 1)", color=INK2, ha="left", va="bottom", fontsize=10)
    a.axhline(C, color=ORANGE, lw=2)
    a.text(4, C + 0.035, f"predicted  C = {C:.4f}…  (Euler product)", color=INK, ha="left", va="bottom", fontsize=10)
    a.errorbar(xs, ys, yerr=es, fmt="o", ms=6, color=AQUA, ecolor=AQUA, elinewidth=1.5, capsize=0,
               markeredgecolor="white", markeredgewidth=1.2, zorder=3,
               label=f"exact enumeration of the grid problem ({N1 / 1e6:.1f}M)")
    a.errorbar(x2, y2, yerr=e2, fmt="o", ms=8, color=BLUE, ecolor=BLUE, elinewidth=1.5, capsize=0,
               markeredgecolor="white", markeredgewidth=1.5, zorder=4,
               label=f"real gridsynth stream, ε = 1e-10 … 1e-60 ({N2 / 1e6:.1f}M)")
    a.legend(frameon=False, loc="center right", fontsize=9.5, bbox_to_anchor=(1.0, 0.42))
    a.set_ylim(0.85, 1.8)
    a.set_xlim(3, 66)
    a.set_xlabel("size of candidate n  (log₁₀ n)")
    a.set_ylabel("primes found ÷ primes Hypothesis 8.3 expects")
    a.set_title(f"Gridsynth candidates are prime {C:.3f}× as often as assumed\n"
                f"{(N1 + N2) / 1e6:.1f}M candidates, mean n from 10⁴ to 10⁶³ (per group), random angles, ±1 s.e.", loc="left", fontsize=12, color=INK)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "img1_ratio.png"), dpi=140, facecolor="white")
    plt.close(fig)


def fig_divisibility():
    style()
    fig, b = plt.subplots(figsize=(7.4, 6.4))
    b.grid(color=GRID, lw=0.8)
    b.set_axisbelow(True)
    for s in ("top", "right"):
        b.spines[s].set_visible(False)
    pd = [pred_div(p) for p in SMALLP]
    nv = [1 / p for p in SMALLP]
    ob = [d / N1 for d in div]
    lo, hi = 5e-5, 0.6
    b.plot([lo, hi], [lo, hi], color=INK2, lw=1, ls=(0, (4, 3)))
    b.scatter(nv, ob, s=44, facecolor="white", edgecolor=ORANGE, lw=1.6, label="naive guess 1/p", zorder=3)
    b.scatter(pd, ob, s=44, color=BLUE, edgecolor="white", lw=1, label="local-density formula", zorder=4)
    off = {3: (8, -10), 7: (-8, -16), 83: (6, -12)}
    for p, x, y in zip(SMALLP, pd, ob):
        if p in off:
            b.annotate(f"p={p}", (x, y), xytext=off[p], textcoords="offset points", fontsize=9, color=INK2)
    b.set_xscale("log")
    b.set_yscale("log")
    b.set_xlim(lo, hi)
    b.set_ylim(lo, hi)
    b.set_xlabel("predicted P(p divides n)")
    b.set_ylabel("observed P(p divides n)")
    b.set_title("Why: n is a norm from Z[√2]\nodd primes p < 100, on the diagonal = correct", loc="left", fontsize=12, color=INK)
    b.legend(frameon=False, loc="upper left", fontsize=10)
    fig.text(0.01, 0.03, r"$C=\frac{\sqrt{2}}{\ln(1+\sqrt{2})}\prod_{p\equiv1\,(8)}\left(1+\frac{1}{p(p-1)}\right)^{2}"
             r"\prod_{p\equiv7\,(8)}\left(1-\frac{1}{p(p-1)}\right)^{2}\prod_{p\equiv\pm3\,(8)}\left(1+\frac{1}{p^4-p^2}\right)$",
             fontsize=9.5, color=INK)
    fig.tight_layout(rect=(0, 0.08, 1, 1))
    fig.savefig(os.path.join(FIG, "img2_divisibility.png"), dpi=140, facecolor="white")
    plt.close(fig)


def fig_impact():
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 15, "axes.edgecolor": INK2,
                         "xtick.color": INK2, "ytick.color": INK2, "axes.labelcolor": INK})
    R = json.load(open(os.path.join(DATA, "sequence_r3", "per_run.json")))
    g = collections.defaultdict(list)
    for r in R:
        g[r["l10"]].append(r)
    L = sorted(g)
    tab = []
    for l in L:
        rs = g[l]
        ok = [r for r in rs if r["first"]]  # runs with no prime inside the recorded stream are censored
        v = [r["first"] for r in ok]
        m = sum(v) / len(v)
        se = (sum((x - m) ** 2 for x in v) / (len(v) - 1)) ** .5 / len(v) ** .5
        tab.append(dict(l=l, n=len(rs), m=m, se=se, p83=sum(r["p83"] for r in rs) / len(rs), pC=sum(r["pC"] for r in rs) / len(rs)))
    x = [r["first"] / r["p83"] for r in R if r["first"]]
    pm = sum(x) / len(x)
    pse = (sum((a - pm) ** 2 for a in x) / (len(x) - 1)) ** .5 / len(x) ** .5
    json.dump(dict(rows=tab, pooled_ratio=pm, pooled_se=pse, n_runs=len(x)), open(os.path.join(DATA, "impact_numbers.json"), "w"), indent=1)

    # ---------- chart 1 ----------
    fig, ax = plt.subplots(figsize=(12, 6.75))
    ax.grid(color=GRID, lw=0.9, which="major")
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    X = [r["l"] for r in tab]
    ax.plot(X, [r["p83"] for r in tab], color=INK2, lw=2.4, ls=(0, (6, 3)), label="what Hypothesis 8.3 predicts")
    ax.plot(X, [r["pC"] for r in tab], color=ORANGE, lw=3, label="refined prediction with C = 1.5552")
    ax.errorbar(X, [r["m"] for r in tab], yerr=[r["se"] for r in tab], fmt="o", ms=11, color=BLUE, ecolor=BLUE, elinewidth=2, capsize=0,
                markeredgecolor="white", markeredgewidth=1.8, zorder=5, label="measured on gridsynth's own candidate stream (±1 s.e.)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.xaxis.set_major_locator(FixedLocator(X))
    ax.xaxis.set_major_formatter(FixedFormatter([rf"$10^{{-{l}}}$" for l in X]))
    ax.xaxis.set_minor_locator(NullLocator())
    yt = [5, 10, 20, 50, 100, 200, 500, 1000]
    ax.yaxis.set_major_locator(FixedLocator(yt))
    ax.yaxis.set_major_formatter(FixedFormatter([str(y) for y in yt]))
    ax.yaxis.set_minor_locator(NullLocator())
    ax.tick_params(axis="x", labelsize=15)
    ax.set_ylim(4, 1600)
    ax.set_xlim(8.5, 1200)
    ax.set_xlabel("precision ε")
    ax.set_ylabel("candidates tried per synthesis")
    ax.set_title("Gridsynth tries about a third fewer candidates than its analysis assumes", loc="left", color=INK, fontsize=18, pad=30)
    ax.text(0, 1.02, f"prime-only gridsynth, 60 random angles per precision (18 at 10⁻¹⁰⁰⁰), {sum(r['n'] for r in tab)} runs, {len(x)} reached a prime",
            transform=ax.transAxes, color=INK2, fontsize=13)
    ax.legend(frameon=False, loc="upper left", fontsize=13.5)
    ax.text(0.985, 0.05, f"measured: {pm:.2f} ± {pse:.2f} × Hypothesis 8.3\nC predicts 1/C = {1 / C:.3f}", transform=ax.transAxes,
            ha="right", va="bottom", fontsize=15, color=INK, bbox=dict(boxstyle="round,pad=0.5", fc="white", ec=GRID))
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "impact_1_candidates.png"), dpi=150, facecolor="white")
    plt.close(fig)

    # ---------- chart 2 ----------
    P = {l: json.load(open(os.path.join(DATA, "runtime_profile", f"prof_e{l}.json"))) for l in (10, 20, 50, 100)}
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(13, 6.5), gridspec_kw=dict(width_ratios=[1, 1.45], wspace=0.32))
    for a in (a1, a2):
        for s in ("top", "right"):
            a.spines[s].set_visible(False)
    labs = ["Hypothesis 8.3", "refined (C)", "measured"]
    vals = [1.0, 1 / C, pm]
    a1.bar(labs, vals, color=[INK2, ORANGE, BLUE], width=0.62)
    a1.errorbar([2], [pm], yerr=[pse], fmt="none", ecolor=INK, elinewidth=2, capsize=6)
    for i, v in enumerate(vals):
        a1.text(i, v + (pse if i == 2 else 0) + 0.03, ["1.00", f"{1 / C:.3f}", "%.2f ± %.2f" % (pm, pse)][i], ha="center", fontsize=14, color=INK)
    a1.set_ylim(0, 1.2)
    a1.set_yticks([0, 0.5, 1.0])
    a1.grid(axis="y", color=GRID)
    a1.set_axisbelow(True)
    a1.set_title("Candidates tried per synthesis\n(relative to Hypothesis 8.3)", loc="left", fontsize=15, color=INK)
    a1.tick_params(axis="x", labelsize=12.5)
    cats = [("grid geometry\n(to_upright)", "to_upright_set_pair", "#b8c7d9"), ("grid enumeration\n(solve_TDGP)", "solve_TDGP", "#8fb0d6"),
            ("number theory\n(diophantine)", "diophantine_dyadic", ORANGE), ("circuit decomposition", "decompose_domega_unitary", "#d9d9d9")]
    ys_ = list(range(4))[::-1]
    Ls = [10, 20, 50, 100]
    for yi, l in zip(ys_, Ls):
        d = P[l]
        T = d["profiled_total_s"]
        left = 0
        for name, key, col in cats:
            w = 100 * d[key]["cum_s"] / T
            a2.barh(yi, w, left=left, color=col, edgecolor="white", height=0.66)
            if key == "diophantine_dyadic":
                a2.text(left + w + 0.8, yi + 0.36, f"{w:.0f}%", va="bottom", fontsize=13, color="#c4531c", fontweight="bold")
            left += w
        a2.barh(yi, 100 - left, left=left, color="#f2f2f2", edgecolor="white", height=0.66)
    a2.set_yticks(ys_)
    a2.set_yticklabels([rf"ε = $10^{{-{l}}}$" for l in Ls])
    a2.set_xlim(0, 100)
    a2.set_xlabel("share of runtime (%)", fontsize=13)
    a2.set_title("Where pygridsynth's time goes (cProfile, 20 angles each)\nthe constant only touches the orange slice", loc="left", fontsize=15, color=INK)
    a2.legend(handles=[Patch(color=c, label=n.replace("\n", " ")) for n, _, c in cats], frameon=False, ncol=2, fontsize=11.5,
              loc="upper center", bbox_to_anchor=(0.5, -0.16))
    fig.subplots_adjust(left=0.07, right=0.98, top=0.84, bottom=0.25)
    fig.savefig(os.path.join(FIG, "impact_2_runtime.png"), dpi=150, facecolor="white")
    plt.close(fig)
    print(json.dumps(dict(pooled=pm, se=pse, n_runs=len(x))))


if __name__ == "__main__":
    fig_ratio()
    fig_divisibility()
    fig_impact()
    print("figures written to", os.path.normpath(FIG), f"(N1={N1}, N2={N2})")
