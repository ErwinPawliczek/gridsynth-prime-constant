# gridsynth-prime-constant

**Numerically, the integers that gridsynth tests for primality are prime $`C = 1.5552\ldots`$ times as often as the Ross–Selinger analysis assumes. This repository gives a heuristic derivation of the exact constant and the data behind it. It is a conjecture, not a proof.**

Evidence for [this post](https://x.com/ErwinPawliczek/status/2129632966657880267) by [@ErwinPawliczek](https://x.com/ErwinPawliczek):
an exact Euler-product constant, a prime-by-prime derivation, and numerics on 3.9 million candidates.

![ratio](figures/img1_ratio.png)

## What is claimed, and what is not

* **Claimed (a conjecture backed by strong numerics).** In gridsynth ([Ross–Selinger, arXiv:1403.2975](https://arxiv.org/abs/1403.2975), Algorithm 7.6),
  the integer $`n`$ produced in step 2(a) is prime with probability $`\approx C\cdot 2/\ln n`$, where $`C=1.555201544601725\ldots`$ is the Euler product below.
  Hypothesis 8.3 of the paper models that probability as $`2/\ln n`$ (a random odd number of the same size).
* **Not claimed: a proof.** Hypothesis 8.3 is still unproven, and so is the value of $`C`$. [`derivation.md`](derivation.md) is a heuristic (sieve-style) derivation
  plus exact algebra and exhaustive checks, not a theorem.
* **Not claimed: a speedup.** Gridsynth's asymptotic runtime statements are unchanged, and the number-theory step is only 2–9% of pygridsynth's runtime (below).
  The finding is that the *constant* in the analysis is off, in gridsynth's favor: it tries about a third fewer candidates than the analysis assumes.
* **A precise reading of "Hypothesis 8.3 is off".** Read as an asymptotic *equality* ("as likely as a random odd number"), it is off by the factor $`C`$.
  Proposition 8.8 only uses a *lower bound* on the prime probability, which holds with room under this model; see [`derivation.md` §6](derivation.md#6-which-part-of-proposition-88-needs-the-hypothesis).

## The constant

```math
C=\frac{\sqrt2}{\ln(1+\sqrt2)}\prod_{p\equiv1\,(8)}\Bigl(1+\frac1{p(p-1)}\Bigr)^{2}\prod_{p\equiv7\,(8)}\Bigl(1-\frac1{p(p-1)}\Bigr)^{2}\prod_{p\equiv\pm3\,(8)}\Bigl(1+\frac1{p^{4}-p^{2}}\Bigr)
```

```math
C = 1.55520154460172536124629818292\ldots\qquad 1/C = 0.643003476605\ldots
```

(`python code/compute_constant.py`: a sieve to $`10^8`$ and an independent 30-digit evaluation with an analytic tail agree to $`9\times10^{-14}`$.)
The prefactor is $`\sqrt2/\ln(1+\sqrt2)=1/L(1,\chi_8)=1.6045563\ldots`$, the reciprocal of the residue of the Dedekind zeta function of $`\mathbb Q(\sqrt2)`$.
Why the product has this form: every candidate is a norm from $`\mathbb Z[\sqrt2]`$, so primes $`\equiv\pm3\pmod 8`$ almost never divide $`n`$ and primes $`\equiv\pm1\pmod 8`$ divide it about twice as often as usual
(7 divides 30% of candidates, not 14%); summing the local densities gives the product. See [`derivation.md`](derivation.md).

![divisibility](figures/img2_divisibility.png)

## Headline numbers

All from the files in `data/`; every number can be regenerated with the scripts in `code/` (see *Reproduce*).

| | result |
|---|---|
| Candidates tested | **3,863,657** (≈ 3.9M): 1,368,395 from an exact enumeration of the scaled grid problem (24 random angles, $`k=12\ldots49`$) and **2,495,262 from pygridsynth's own candidate stream** at $`\varepsilon=10^{-10}\ldots10^{-60}`$ (120 random angles per precision); mean $`\log_{10}n`$ runs from 4 to 63 across the groups (63.0 at $`\varepsilon=10^{-60}`$; these are group means, not maxima) |
| Prime rate vs Hypothesis 8.3, gridsynth stream, pooled over $`\varepsilon\le10^{-20}`$ (mean $`n\ge10^{23}`$) | **$`1.551\pm0.006`$** (1,907,184 candidates, 73,541 primes); $`C=1.5552`$ |
| Same, every precision | between 1.537 and 1.563, each within $`1.1\sigma`$ of $`C`$ (table below); $`\chi^2=2.9`$ on 8 d.o.f. |
| Exact enumeration, $`k\ge28`$ | $`1.558\pm0.004`$ (791,752 candidates). Over all $`k`$ the enumeration gives $`1.538\pm0.003`$: the ratio rises from 1.51 at $`k=12`$–$`19`$ to about 1.56 as $`n`$ grows, a finite-size effect |
| Candidates tried before the first prime (prime-only gridsynth, 436 runs, $`\varepsilon=10^{-10}\ldots10^{-1000}`$) | **$`0.66\pm0.03`$** $`\times`$ the Hypothesis 8.3 prediction; $`1/C=0.643`$ |
| Share of pygridsynth 2.0.0 runtime in the number-theory step (cProfile, 20 angles per precision) | $`2.2\%`$ ($`\varepsilon=10^{-10}`$), $`3.1\%`$ ($`10^{-20}`$), $`7.1\%`$ ($`10^{-50}`$), $`9.4\%`$ ($`10^{-100}`$) |
| Independence of prime flags along the enumeration order | autocorrelation at lags 1, 2, 3, 5, 10: all $`\lvert r\rvert\le0.005`$ (s.e. 0.001–0.003), 3.2M flags |
| $`1/L(1,\chi_8)`$ normalization on random elements of $`\mathbb Z[\sqrt2]`$ (no $`\mathbb Z[\omega]`$ structure) | seven box shapes, ratios 1.589 to 1.627 vs predicted $`1.6046`$, all within $`1.2\sigma`$ |

Gridsynth stream, per precision (`python code/analyze_stream.py`):

| $`\varepsilon`$ | mean $`\log_{10}n`$ | candidates | primes | ratio $`\pm1`$ s.e. | $`z`$ vs $`C`$ |
|---|---|---|---|---|---|
| 1e-10 | 13.0 | 278,405 | 29,036 | 1.5524 ± 0.0091 | −0.30 |
| 1e-15 | 18.0 | 309,673 | 23,277 | 1.5572 ± 0.0102 | +0.20 |
| 1e-20 | 23.2 | 411,796 | 23,989 | 1.5516 ± 0.0100 | −0.36 |
| 1e-25 | 28.1 | 324,192 | 15,484 | 1.5415 ± 0.0124 | −1.10 |
| 1e-30 | 32.9 | 251,786 | 10,387 | 1.5625 ± 0.0153 | +0.48 |
| 1e-40 | 42.8 | 249,082 | 7,776 | 1.5372 ± 0.0174 | −1.03 |
| 1e-50 | 53.2 | 377,339 | 9,589 | 1.5572 ± 0.0159 | +0.13 |
| 1e-60 | 63.0 | 292,989 | 6,316 | 1.5624 ± 0.0197 | +0.36 |

"Ratio" is (primes found) / (sum over candidates of $`2/\ln n`$). For small $`n`$ the ratio is lower (1.51 for $`k=12`$ to $`19`$, with $`\ln n\approx10`$), the usual finite-size effect.
Candidates tried per synthesis (prime-only gridsynth, `python code/analyze_sequence.py`):

| $`\varepsilon`$ | runs | measured | Hypothesis 8.3 | refined (with $`C`$) |
|---|---|---|---|---|
| 1e-10 | 60 | 7.6 ± 1.1 | 12.1 | 7.6 |
| 1e-20 | 60 | 17.4 ± 2.0 | 24.0 | 15.3 |
| 1e-40 | 60 | 36.3 ± 4.1 | 47.4 | 30.3 |
| 1e-60 | 60 | 38.5 ± 4.9 | 70.6 | 45.3 |
| 1e-100 | 60 | 70.0 ± 9.8 | 116.9 | 75.0 |
| 1e-200 | 60 | 154.4 ± 23.9 | 232.4 | 149.3 |
| 1e-500 | 60 | 393.7 ± 54.7 | 578.2 | 371.6 |
| 1e-1000 | 18 | 824.7 ± 185.8 | 1154.2 | 742.0 |

("runs" counts all sequences; at 1e-500 two of them never reached a prime inside the recorded stream and are left out of the mean, see Caveats.)

![candidates tried](figures/impact_1_candidates.png)
![runtime share](figures/impact_2_runtime.png)

## The Hooley connection

Remove the factor $`1/L(1,\chi_8)`$ and what is left, $`\prod_pH_p=0.96924085610\ldots`$, has one factor $`1+\chi(\pi)/(q(q-1))`$ for each prime $`\pi`$ of $`\mathbb Z[\sqrt2]`$ (norm $`q`$, $`\chi`$ = the quadratic character of $`\mathbb Q(\omega)/\mathbb Q(\sqrt2)`$).
That is the shape of Hooley's constant for $`N=p+x^2+y^2`$ (Hooley 1957; Heath-Brown, [arXiv:2212.12587](https://arxiv.org/abs/2212.12587)), carried over from $`\mathbb Z`$ to $`\mathbb Z[\sqrt2]`$:
gridsynth's equation $`2^k=\alpha+|v|^2`$ (with $`\alpha=2^k\xi`$, $`v\in\mathbb Z[\omega]`$, $`\lvert v\rvert^2=N_{\mathbb Q(\omega)/\mathbb Q(\sqrt2)}(v)`$) is a "prime plus a binary norm form" problem over $`\mathbb Z[\sqrt2]`$.
The match of the local factors is checked exactly in `verify_derivation.py`. The identification is ours: a literature search found no published constant for Hypothesis 8.3.
It is a structural remark, not a claim that Hooley's theorem applies (see [`derivation.md` §5](derivation.md#5-the-hooley-connection)).

## Reproduce

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt            # Python 3.13; pinned versions
cd code
python compute_constant.py                 # C to 30 digits, two independent ways      (~6 s)
python verify_derivation.py                # every formula in derivation.md            (~5 s)
python analyze_stream.py                   # table above, gridsynth stream
python analyze_enumeration.py              # exact enumeration + per-prime divisibility
python analyze_sequence.py                 # candidates tried + independence tests (reads data/sequence_r3_raw.tar.gz)
python make_figures.py                     # figures/*.png and data/impact_numbers.json
./run_all.sh                               # everything above plus the validation scripts
```

Regenerating the raw data (the stored files are exactly what these commands produce; the first records of the stream, sequence and enumeration files were re-run and reproduce exactly):

| data | command | cost |
|---|---|---|
| `data/stream_r2/e{L}_s{S}.jsonl` | `python gridsynth_stream.py $((L*100+S)) 40 L 5 20000 out.jsonl` for $`L\in\{10,15,20,25,30,40,50,60\}`$, $`S\in\{1,2,3\}`$ | seconds to minutes each |
| `data/sequence_r3_raw.tar.gz` (members `e{L}_s{S}.jsonl`) | `python gridsynth_sequence.py $((L*10+S)) 20 L 5000 out.jsonl` for $`L\in\{10,20,40,60,100,200,500\}`$, $`S\in\{1,2,3\}`$ and 6 angles instead of 20 for $`L=1000`$ | up to hours at $`10^{-1000}`$ |
| `data/enumeration_r1.jsonl` | `python enumerate_candidates.py $((1000+i)) 20 12 64 2000 w$i.jsonl`, $`i=1\ldots24`$; the stored file keeps the first angle of each worker, $`k=12\ldots49`$ (cost grows like $`2^{k/3}`$) | hours |
| `data/norm_check/` | `python norm_check.py SEED LOG10_X LOG10_DELTA 400000` (the seeds of the stored runs were not recorded; seeds 1, 2, 3, 7, 10, 11, 17, 42 at $`X=10^{10}`$, $`\delta=10^{-8}`$ give 1.602–1.619) | 30 s each |
| `data/runtime_profile/` | `python profile_share.py L 20` | seconds to minutes |

Validation scripts: `test_enumerator.py` (the exact grid enumerator against brute force over all $`(a,b,c,d)`$: 16,633 candidates, 0 mismatches) and
`validate_solvability_rule.py` (the solvability rule used for the end-to-end counts against pygridsynth's Diophantine solver: 8,002 fully factored candidates, 9 first-try disagreements, all of them solvable with another random seed).

## Layout

```
README.md  derivation.md  LICENSE  CITATION.cff  requirements.txt
code/      compute_constant.py  verify_derivation.py  common.py
           enumerate_candidates.py  test_enumerator.py                (exact scaled grid problem, independent of pygridsynth)
           gridsynth_stream.py  gridsynth_sequence.py                 (pygridsynth's own candidate stream)
           analyze_enumeration.py  analyze_stream.py  analyze_sequence.py  extract_per_run.py
           norm_check.py  profile_share.py  validate_solvability_rule.py  make_figures.py  run_all.sh
data/      enumeration_r1.jsonl  stream_r2/  sequence_r3/  sequence_r3_raw.tar.gz  norm_check/  runtime_profile/  impact_numbers.json
figures/   img1_ratio.png  img2_divisibility.png  impact_1_candidates.png  impact_2_runtime.png
```

Data records are one JSON object per (angle, denominator exponent) with the counts of candidates, primes, the expected number $`\sum2/\ln n`$, $`\sum\ln n`$, and the counts of candidates divisible by each odd prime below 100;
the `sequence_r3` records hold, for one angle, the full ordered list of $`\ln n`$ and prime flags.

## Caveats

* **Heuristic, not proof.** $`C`$ rests on $`v`$ being equidistributed modulo small primes and on independence across primes. The numerics support both, but they are numerics.
* **Standard errors** are Poisson ($`\pm\sqrt{\text{primes}}`$) and treat candidates as independent. Candidates from one angle and level are not independent, so errors may be slightly understated.
  The per-precision ratios are consistent with $`C`$ ($`\chi^2=2.9`$ on 8 d.o.f.), but the per-prime divisibility $`z`$-scores for small primes are over-dispersed ($`\chi^2\approx40`$ on 24 d.o.f. for the enumeration data); see [`derivation.md` §7](derivation.md#7-what-is-verified-and-the-limits).
  In particular, inert primes ($`\equiv\pm3\bmod 8`$) with $`p\ge43`$ divide small-$`k`$ candidates 3–19% more often than the formula predicts; for $`k\ge28`$ and in the gridsynth stream this excess is not seen.
* **Two kinds of candidates.** The 1.37M "exact enumeration" candidates solve the scaled grid problem with $`\varepsilon`$ tuned per $`k`$ to give about 1,500 candidates per level; they are not gridsynth's $`\varepsilon`$ schedule.
  The 2.5M "gridsynth stream" candidates are pygridsynth 2.0.0's own `solve_TDGP` output at levels $`k_0\ldots k_0+5`$ for each target precision.
* **Size of $`n`$.** The pooled figure covers the precisions $`\varepsilon\le10^{-20}`$ (mean $`n\ge10^{23}`$); individual $`n`$ are not binned by size. The figure attached to the post says "n up to 10^63": that is the mean $`n`$ at $`\varepsilon=10^{-60}`$ (the mean of $`\log_{10}n`$ is 63.0), not the largest candidate.
* **Ross–Selinger Table 1 is not comparable.** It counts candidates tried by their Haskell code, which also accepts composite $`n`$ that it can factor with bounded effort, a different stopping rule from "prime only".
  `analyze_sequence.py` prints it next to the prime-only and bounded-factoring variants for reference, and it falls between the $`10^4`$- and $`10^6`$-smooth variants, as expected. It is not in the figures.
* **The runtime profile is pygridsynth 2.0.0 (Python), not Qiskit's rsgridsynth (Rust).** The "number theory" slice is `diophantine_dyadic` (factoring, primality, and the Diophantine solve); it is the only part $`C`$ concerns.
  Percentages come from `data/runtime_profile/` (20 random angles per precision, measured under cProfile, whose per-call overhead is not uniform across functions); other runs on other machines will differ.
* **Censoring.** The recorded stream stops after 5,000 candidates or 7 denominator levels, whichever comes first. Two of the 438 sequences at $`\varepsilon=10^{-500}`$ (recorded lengths 41 and 576) ended that way before a prime appeared and are excluded from the 436 runs. Their true stopping index is larger than their length, so dropping them biases the mean at $`10^{-500}`$ down slightly (by about 2–3% under the model, against a standard error of 14%).
* **Primality** is tested with `gmpy2.is_prime` (Miller–Rabin, 25–30 rounds), a probabilistic test.
* **Not shown here:** a proof of any lower bound for the prime probability, other gate sets (Clifford+V, golden gates), and a measurement on Qiskit's Rust implementation.

## Related work

* N. J. Ross, P. Selinger, *Optimal ancilla-free Clifford+T approximation of z-rotations*, [arXiv:1403.2975](https://arxiv.org/abs/1403.2975) (Hypothesis 8.3, Proposition 8.8, Table 1).
* P. Selinger, *Efficient Clifford+T approximation of single-qubit operators*, [arXiv:1212.6253](https://arxiv.org/abs/1212.6253) (the earlier statement of the hypothesis, as Hypothesis 29; there it is already one-sided, "asymptotically no smaller than for general odd numbers", which the refined model satisfies).
* H. Morisaki, K. Sano, S. Akibue, *Optimal ancilla-free Clifford+T synthesis for general single-qubit unitaries*, [arXiv:2510.05816](https://arxiv.org/abs/2510.05816):
  an unconditional analysis for a different, exponential-time algorithm ($`\varepsilon^{-1/2-o(1)}`$ for the deterministic version); it asks whether T-optimal synthesis of general unitaries is possible in polylog(1/ε) time.
* K. Sano, H. Morisaki, S. Akibue, *Asymptotic gate count bounds for ancilla-free single-qubit synthesis with arithmetic gates*, [arXiv:2510.07627](https://arxiv.org/abs/2510.07627).
* S. Yamamoto, N. Yoshioka, *pygridsynth*, [arXiv:2604.21333](https://arxiv.org/abs/2604.21333) (the implementation whose candidate stream is measured here).
* C. Hooley, *On the representation of a number as the sum of two squares and a prime*, Acta Math. 97 (1957); D. R. Heath-Brown, *Equidistribution for solutions of $`p+m^2+n^2=N`$, and for Châtelet surfaces*, [arXiv:2212.12587](https://arxiv.org/abs/2212.12587).

No published constant or correction factor for Hypothesis 8.3 was found in these or the other gridsynth-family papers checked, and no proof of the hypothesis. If you know of one, please open an issue.

## License and citation

Code (`code/`): MIT. Text (`README.md`, `derivation.md`), data (`data/`) and figures (`figures/`): [CC-BY-4.0](https://creativecommons.org/licenses/by/4.0/). Cite via [`CITATION.cff`](CITATION.cff).
