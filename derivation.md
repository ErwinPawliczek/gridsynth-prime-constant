# Derivation of the constant $`C`$

This note derives the constant

```math
C \;=\; \frac{\sqrt2}{\ln(1+\sqrt2)}\;
\prod_{p\equiv 1\,(8)}\Bigl(1+\frac1{p(p-1)}\Bigr)^{2}\;
\prod_{p\equiv 7\,(8)}\Bigl(1-\frac1{p(p-1)}\Bigr)^{2}\;
\prod_{p\equiv \pm3\,(8)}\Bigl(1+\frac1{p^{4}-p^{2}}\Bigr)
\;=\;1.555201544601725361246298\ldots
```

**Status.** Sections 1–3 are a *heuristic* (Bateman–Horn / sieve style) derivation: it assumes the integers
`n` are equidistributed modulo each small prime and that different primes act independently. Nothing here proves
Hypothesis 8.3 of Ross–Selinger, or even the value of $`C`$. What *is* exact is the algebra (Section 3), the arithmetic of
the local densities (checked by exhaustive counting, Section 2) and the numerical evaluation of the product
(Section 4). Every formula below is re-checked numerically by [`code/verify_derivation.py`](code/verify_derivation.py)
and [`code/compute_constant.py`](code/compute_constant.py); the results are quoted where they are used.

## 0. Setting

Let $`\omega=e^{i\pi/4}`$, $`K=\mathbb Q(\omega)`$, $`F=\mathbb Q(\sqrt2)`$, with rings of integers $`\mathbb Z[\omega]`$ and
$`\mathbb Z[\sqrt2]`$. Gridsynth (Ross–Selinger, arXiv:1403.2975, Algorithm 7.6) enumerates candidates
$`u=v/\sqrt2^{\,k}`$ with $`v\in\mathbb Z[\omega]`$ and least denominator exponent $`k`$, forms

```math
\xi \;=\; 1-u^\dagger u \;=\; \frac{\alpha}{2^k},\qquad \alpha \;=\; 2^k - v^\dagger v\;\in\;\mathbb Z[\sqrt2],
```

and lets $`n`$ be the odd part of the integer $`N(\alpha)=\alpha\alpha^\bullet`$ ($`\bullet`$ = the Galois conjugate
$`\sqrt2\mapsto-\sqrt2`$). Lemma 8.4 of the paper gives $`n=0`$ or $`n\equiv1 \pmod 8`$; Lemma 8.5 gives $`n\le 4^k`$.
Note that $`v^\dagger v=N_{K/F}(v)`$, so the defining equation is the Linnik-type "prime plus a norm form" problem

```math
2^k \;=\; \alpha + N_{K/F}(v)\qquad(\alpha=2^k\xi\in\mathbb Z[\sqrt2]),
```

with $`N(\alpha)`$ required to be (a power of $`2`$ times) a prime.

Hypothesis 8.3 says that $`n`$ is prime with the probability $`2/\ln n`$ of a random odd integer of that size.
The claim of this repository is that the correct constant of proportionality is $`C`$:

```math
\Pr[n\text{ prime}] \;\approx\; C\cdot\frac{2}{\ln n}.
```

## 1. The heuristic

For a random integer $`m`$, $`\Pr[m\text{ prime}]=1/\ln m`$, and $`\Pr[p\nmid m]=1-1/p`$ for each prime $`p`$.
If instead $`n`$ is divisible by the prime $`p`$ with probability $`\rho_p`$, the standard sieve heuristic
(Bateman–Horn, Hardy–Littlewood) corrects the prime probability by

```math
S_p=\frac{1-\rho_p}{1-1/p}, \qquad \Pr[n\text{ prime}]\;\approx\;\frac{1}{\ln n}\prod_p S_p .
```

We condition on $`n`$ being the odd part (so $`p=2`$ plays no role) and compare with a random odd integer,
$`2/\ln n`$. Hence

```math
C=\prod_{p\ \mathrm{odd}} S_p,\qquad S_p=\frac{\Pr[p\nmid n]}{1-1/p}. \tag{1}
```

The assumption: $`v`$ is equidistributed modulo $`p`$ (that is, the four coordinates of $`v\in\mathbb Z[\omega]/p`$ are uniform),
for each odd prime $`p`$ separately. Different primes $`p`$ are then independent, and so are the different prime ideals above one $`p`$ (Chinese remainder theorem).

## 2. Local densities

Let $`\pi`$ be a prime of $`\mathbb Z[\sqrt2]`$ above an odd prime $`p`$, with residue field of size $`q=N\pi`$. Let $`\chi(\pi)=+1`$ if $`\pi`$
splits in $`K/F`$ and $`\chi(\pi)=-1`$ if it is inert. Because $`2^k`$ is a unit mod $`\pi`$,

```math
\pi\mid\alpha \iff N_{K/F}(v)\equiv 2^k \pmod\pi .
```

The norm $`N_{K/F}`$ from the quadratic algebra $`\mathcal O_K/\pi`$ over $`\mathbb F_q`$ is $`(a,b)\mapsto ab`$ on $`\mathbb F_q\times\mathbb F_q`$ if $`\chi=+1`$
and $`x\mapsto x^{q+1}`$ on $`\mathbb F_{q^2}`$ if $`\chi=-1`$. Either way it takes each non-zero value exactly $`q-\chi(\pi)`$ times, so

```math
\rho(\pi)=\Pr[\pi\mid\alpha]=\frac{q-\chi(\pi)}{q^2}. \tag{2}
```

Finally $`p\mid N(\alpha)`$ iff some $`\pi\mid p`$ divides $`\alpha`$ (the conjugate $`\alpha^\bullet`$ is divisible by $`\pi^\bullet`$, which is again
a prime over $`p`$). The splitting of $`p`$ depends only on $`p \bmod 8`$:

| $`p \bmod 8`$ | $`p`$ in $`F=\mathbb Q(\sqrt2)`$ | primes $`\pi\mid p`$ | $`q`$ | $`\chi(\pi)`$ (is $`-1`$ a square mod $`\pi`$?) | $`\rho(\pi)`$ |
|---|---|---|---|---|---|
| $`1`$ | splits ($`2`$ is a square mod $`p`$) | two | $`p`$ | $`+1`$ ($`-1`$ is a square mod $`p`$) | $`(p-1)/p^2`$ |
| $`7`$ | splits | two | $`p`$ | $`-1`$ ($`-1`$ is not a square mod $`p`$) | $`(p+1)/p^2`$ |
| $`3,\,5`$ | inert ($`2`$ is not a square mod $`p`$) | one | $`p^2`$ | $`+1`$ ($`-1`$ is always a square in $`\mathbb F_{p^2}`$) | $`(p^2-1)/p^4`$ |

Consequently

```math
\Pr[p\mid n]=
\begin{cases}
1-\bigl(1-\tfrac{p-1}{p^2}\bigr)^2 \approx 2/p & p\equiv1\ (8),\\[2pt]
1-\bigl(1-\tfrac{p+1}{p^2}\bigr)^2 \approx 2/p & p\equiv7\ (8),\\[2pt]
\tfrac{p^2-1}{p^4}\approx 1/p^2 & p\equiv\pm3\ (8).
\end{cases}\tag{3}
```

This is the reason for the shape of the data (`figures/img2_divisibility.png`):

* **Primes $`\equiv\pm3 \pmod 8`$ almost never divide $`n`$.** They are inert in $`\mathbb Z[\sqrt2]`$, so $`p\mid N(\alpha)`$ requires $`p\mid\alpha`$ itself, and
  a random element of $`\mathbb Z[\sqrt2]`$ is divisible by the norm-$`p^2`$ prime with probability about $`1/p^2`$, not $`1/p`$.
* **Primes $`\equiv\pm1 \pmod 8`$ divide $`n`$ about twice as often as for a random integer.** They split into two primes of norm $`p`$, each of which divides $`\alpha`$ with probability about $`1/p`$.
  For example $`p=7`$ divides $`720/2401=29.99\%`$ of the candidates (exact count over all of $`\mathbb Z[\omega]/7`$), not $`1/7=14.3\%`$.

**Check (exhaustive).** `verify_derivation.py` runs over *all* $`p^4`$ residues of $`v\in\mathbb Z[\omega]/p`$ for $`p=3,5,\dots,41`$ and four values of $`k`$, forms
$`N(2^k-v^\dagger v)\bmod p`$, and compares the exact count with (3) as rational numbers. All 48 comparisons are exact equalities; e.g.

| $`p`$ | $`p\bmod 8`$ | count / $`p^4`$ | $`\Pr[p\mid n]`$ from (3) | naive $`1/p`$ |
|---|---|---|---|---|
| 3 | 3 | 8/81 = 0.098765 | 0.098765 | 0.333333 |
| 7 | 7 | 720/2401 = 0.299875 | 0.299875 | 0.142857 |
| 17 | 1 | 8992/83521 = 0.107662 | 0.107662 | 0.058824 |
| 41 | 1 | 132880/2825761 = 0.047025 | 0.047025 | 0.024390 |

It also checks, for all primes below 5000, the splitting facts in the table ($`2`$ and $`-1`$ squares mod $`p`$ in the stated classes). The agreement of (3) with the
*measured* divisibility of real candidates is in `python code/analyze_enumeration.py` (24 primes below 100, 1.37M candidates). See Section 7 for what that comparison does and does not show.

## 3. The Euler product

Insert (3) into (1). With $`\chi_8(p)=+1`$ for $`p\equiv\pm1\ (8)`$ and $`-1`$ for $`p\equiv\pm3\ (8)`$:

* $`p\equiv1\ (8)`$:
  $`S_p=\dfrac{\bigl(\tfrac{p^2-p+1}{p^2}\bigr)^2}{1-1/p}=\dfrac{(p^2-p+1)^2}{p^3(p-1)}=\Bigl(1-\dfrac1p\Bigr)\Bigl(1+\dfrac{1}{p(p-1)}\Bigr)^2.`$
* $`p\equiv7\ (8)`$:
  $`S_p=\dfrac{(p^2-p-1)^2}{p^3(p-1)}=\Bigl(1-\dfrac1p\Bigr)\Bigl(1-\dfrac{1}{p(p-1)}\Bigr)^2.`$
* $`p\equiv\pm3\ (8)`$:
  $`S_p=\dfrac{p^4-p^2+1}{p^3(p-1)}=\Bigl(1+\dfrac1p\Bigr)\Bigl(1+\dfrac{1}{p^4-p^2}\Bigr).`$

In all three cases $`S_p=\bigl(1-\chi_8(p)/p\bigr)\,H_p`$ with $`H_p`$ the factor displayed in the formula for $`C`$, and, written over primes
of $`\mathbb Z[\sqrt2]`$ with the character $`\chi`$ of $`K/F`$,

```math
H_p=\prod_{\pi\mid p}\Bigl(1+\frac{\chi(\pi)}{q_\pi(q_\pi-1)}\Bigr). \tag{4}
```

(`verify_derivation.py` checks both identities in exact rational arithmetic for all odd primes $`p\lt 20000`$.)

So $`C=\prod_p(1-\chi_8(p)/p)\cdot\prod_p H_p`$. The second product converges absolutely, since $`H_p=1+O(p^{-2})`$.
The first converges (conditionally, ordered by $`p`$) to $`1/L(1,\chi_8)`$, and by the class number formula for $`\mathbb Q(\sqrt2)`$
(class number $`1`$, regulator $`\ln(1+\sqrt2)`$, discriminant $`8`$)

```math
L(1,\chi_8)=\frac{2\,h\,R}{\sqrt{D}}=\frac{\ln(1+\sqrt2)}{\sqrt2},\qquad\text{so}\qquad
\prod_{p\ \mathrm{odd}}\Bigl(1-\frac{\chi_8(p)}{p}\Bigr)=\frac{\sqrt2}{\ln(1+\sqrt2)}=1.604556323\ldots
```

This gives the formula at the top. (Numerically: $`L(1,\chi_8)=0.62322524014\ldots`$ from mpmath, and the partial product over odd primes $`\lt 10^7`$ is $`1.60452`$.)

**Archimedean and 2-adic normalization (independent check).** The factor $`1/L(1,\chi_8)`$ is exactly the statement that a random element of
$`\mathbb Z[\sqrt2]`$ of norm about $`x`$ is a prime element with probability $`1/(\operatorname{res}_{s=1}\zeta_F\cdot\ln x)`$ (prime ideal theorem; $`\operatorname{res}\zeta_F=L(1,\chi_8)`$).
Conditioning on $`\sqrt2\nmid\alpha`$ multiplies this by $`2`$, the same factor $`2`$ that turns $`1/\ln m`$ into $`2/\ln m`$ for odd integers $`m`$, so the 2-adic ratio is exactly $`1`$.
To test just this normalization, independent of the $`\mathbb Z[\omega]`$ structure, [`code/norm_check.py`](code/norm_check.py) samples random
$`\alpha=a+b\sqrt2`$ with $`a`$ odd in boxes $`0\lt \alpha\lt \delta X`$, $`0\lt \alpha^\bullet\lt X`$ and measures $`\Pr[N(\alpha)\text{ prime}]/(2/\ln N)`$. The prediction is $`1.6046`$ for every box shape:

| $`X`$ | $`\delta`$ | mean $`\log_{10}n`$ | ratio $`\pm1`$ s.e. |
|---|---|---|---|
| $`10^{10}`$ | $`10^{-8}`$ | 11.1 | $`1.6131\pm0.0072`$ |
| $`10^{10}`$ | $`1`$ | 19.1 | $`1.6105\pm0.0094`$ |
| $`10^{20}`$ | $`10^{-18}`$ | 21.1 | $`1.6078\pm0.0099`$ |
| $`10^{20}`$ | $`1`$ | 39.1 | $`1.5894\pm0.0134`$ |
| $`10^{40}`$ | $`10^{-38}`$ | 41.1 | $`1.6135\pm0.0138`$ |
| $`10^{40}`$ | $`1`$ | 79.1 | $`1.6268\pm0.0192`$ |
| $`10^{60}`$ | $`10^{-58}`$ | 61.1 | $`1.6161\pm0.0169`$ |

(400,000 samples each; the raw lines are in `data/norm_check/`. All seven are within 1.2 standard errors of $`1.6046`$.)
The Galois-structure $`\alpha=2^k-N_{K/F}(v)`$ then corrects $`1.6046`$ down to $`C=1.5552`$ through the factors $`H_p`$.

## 4. Computing $`C`$ to many digits

`python code/compute_constant.py` evaluates the product two ways.

**A. Truncated product.** Segmented sieve plus a float64 sum of logarithms, truncated at $`P`$. The truncated product converges quickly because the terms
are $`\pm 2/p^2`$ (for $`p\equiv\pm1\bmod 8`$) and $`1/p^4`$ (for $`p\equiv\pm3\bmod 8`$). The $`\pm2/p^2`$ terms are of both signs,
which cancels to leading order, because $`\sum_{p\gt P,\,p\equiv1(8)}p^{-2}-\sum_{p\gt P,\,p\equiv7(8)}p^{-2}`$ is a difference of two
nearly equal tails. The error is not monotone in $`P`$:

| primes $`\le P`$ | $`C_P`$ | $`C_P-C`$ |
|---|---|---|
| $`10^3`$ | 1.555204692112 | $`+3.2\times10^{-6}`$ |
| $`10^4`$ | 1.555201719643 | $`+1.7\times10^{-7}`$ |
| $`10^5`$ | 1.555201551656 | $`+7.1\times10^{-9}`$ |
| $`10^6`$ | 1.555201544593 | $`-9.2\times10^{-12}`$ |
| $`10^7`$ | 1.555201544603 | $`+1.3\times10^{-12}`$ |
| $`10^8`$ | 1.555201544602 | $`+9.0\times10^{-14}`$ |

so 12 digits are stable from $`P=10^7`$ on.

**B. High precision with an analytic tail.** Write $`\ln\bigl(\text{factor at }p\bigr)=\sum_{j\ge2}a_{r,j}\,p^{-j}`$ for the residue class $`r=p\bmod 8`$ (exact rational coefficients from the series of
$`2\ln\!\bigl(1\pm\tfrac{x^2}{1-x}\bigr)`$ and $`\ln\!\bigl(1+\tfrac{x^4}{1-x^2}\bigr)`$, $`x=1/p`$). Multiply out only the primes $`p\le P_0`$; for the tail use

```math
\sum_{\substack{p\gt P_0\\ p\equiv r\,(8)}}p^{-s}=\frac14\sum_{\chi\bmod 8}\chi(r)\Bigl(P(s,\chi)-\sum_{p\le P_0}\chi(p)p^{-s}\Bigr),\qquad
P(s,\chi)=\sum_{m\ge1}\frac{\mu(m)}{m}\ln L(ms,\chi^m),
```

where the last identity is Möbius inversion of $`\ln L(s,\chi)=\sum_k \tfrac1k P(ks,\chi^k)`$ (for the real characters mod 8, $`\chi^m=\chi`$ for odd $`m`$ and the principal character for even $`m`$).
All $`L`$-values are computed by mpmath. This needs no sieve beyond $`P_0`$ and converges geometrically. With $`P_0=100`$ and $`P_0=1000`$ the results agree to $`7\times10^{-44}`$:

```math
\boxed{C=1.55520154460172536124629818292\ldots}
```

with $`C/\bigl(\sqrt2/\ln(1+\sqrt2)\bigr)=0.96924085610086770371`$ and $`1/C=0.643003476605`$. Method A, run to $`10^8`$, agrees with this value to $`9\times10^{-14}`$.

## 5. The Hooley connection

Removing the prefactor $`1/L(1,\chi_8)`$ leaves $`\prod_p H_p=0.9692408561\ldots`$, and by (4) each factor has the form $`1+\chi(\pi)/(q(q-1))`$.
Over $`\mathbb Q`$, the Hardy–Littlewood / Hooley problem $`N=p+x^2+y^2`$ has the singular series
$`\prod_{p\gt 2}\bigl(1+\chi_{-4}(p)/(p(p-1))\bigr)`$ times factors for $`p\mid N`$ (Hooley, *Acta Math.* 97 (1957); the constant as quoted in Heath-Brown, arXiv:2212.12587).
Gridsynth's equation $`2^k=\alpha+N_{K/F}(v)`$ is the same problem with $`\mathbb Z`$ replaced by $`\mathbb Z[\sqrt2]`$, "sum of two squares" replaced by the norm form of $`K/F`$, and
$`\chi_{-4}`$ replaced by the quadratic character of $`K/F`$; for $`N=2^k`$ there are no $`p\mid N`$ terms apart from the ramified prime.
For comparison the product over $`\mathbb Q`$ is $`\prod_{3\le p\le10^7}(1+\chi_{-4}(p)/(p(p-1)))=0.85117\ldots`$.

We checked the *shape* of the local factors (identity (4), exact) and the normalisation of the leading factor (Section 3). This identification is ours:
a literature search found no published constant or correction factor for Hypothesis 8.3, and no proof of the hypothesis. It is a structural remark,
not a claim that Hooley's theorem applies: Hooley and Linnik's methods control averages over a large range of $`N`$, while gridsynth uses one fixed target and $`O(\log)`$ candidates.

## 6. Which part of Proposition 8.8 needs the hypothesis

The proof of Prop. 8.8 (Ross–Selinger, §8.2) uses Hypothesis 8.3 in two places:

1. **A lower bound on the prime probability.** By Lemma 8.5, $`n_j\le 4^{k_j}`$, and the proof takes
   $`p_j:=2/\ln(4^{k_j})`$ (eq. 16) as a lower bound for $`\Pr[n_j\text{ prime}]`$: "asymptotically no smaller than that of a random odd integer less than $`4^{k_j}`$".
   Only the *inequality* $`\Pr[n_j\text{ prime}]\gtrsim p_j`$ is used; no upper bound on the prime probability appears anywhere in the proof.
2. **Independence**, to write $`\Pr[j_0\gt j]\le\prod_{i\le j}(1-p_i)\le(1-p_j)^j`$ (eq. 18–19).

Everything after that (eqs. 17–25, Lemma 8.6) is deterministic. So the conclusions $`E(j_0)=O(k_2)=O(\log(1/\varepsilon))`$ and $`E(m)=m''+O(\log\log(1/\varepsilon))`$ go through
under any hypothesis of the form "$`\Pr[n_j\text{ prime}\mid\text{earlier outcomes}]\ge c/k_j`$ for an absolute constant $`c\gt 0`$".

Under the refined model, $`\Pr[n_j\text{ prime}]\approx 2C/\ln n_j\ge C\,p_j\gt p_j`$, since $`n_j\le4^{k_j}`$ and $`C\gt 1`$. **So the inequality Prop. 8.8 needs holds with room; what fails is the literal asymptotic
equality "as likely as a random odd number".** Two consequences, both heuristic:

* The $`O(\cdot)`$ statements of Prop. 8.8 are unchanged. The implied constant in $`E(j_0)=O(k_2)`$ would improve by a factor of about $`1/C`$ (compare the measured $`0.66\pm0.03`$ against $`1/C=0.643`$ below); we have not re-derived Lemma 8.6 with explicit constants.
* The bound $`n\le4^k`$ is itself far from tight in practice. In the gridsynth stream, $`n\approx1/\varepsilon`$, not $`4^k\approx\varepsilon^{-3}`$: the mean $`\ln 4^k/\ln n`$ is
  $`2.67,\ 2.80,\ 2.91,\ 2.93`$ at $`\varepsilon=10^{-10},10^{-20},10^{-40},10^{-60}`$ (`verify_derivation.py`, item 6). So the true prime probability per candidate is about
  $`C\ln4^k/\ln n\approx 4.2`$–$`4.6`$ times the $`p_j`$ that the proof uses.

On the measured side: the end-to-end number of candidates tried by prime-only gridsynth is $`0.66\pm0.03`$ times the Hypothesis 8.3 prediction (436 runs; $`1/C=0.643`$), and the autocorrelations of the
prime indicators along the enumeration order are all below $`0.005`$ in absolute value at lags 1, 2, 3, 5 and 10 (3.2M candidates), i.e. no detectable dependence ([README](README.md)).
A proof of independence or of any lower bound for $`\Pr[n_j\text{ prime}]`$ is not provided here.

## 7. What is verified, and the limits

| Claim | How it is checked | Result |
|---|---|---|
| Local densities (3) | exhaustive counting over $`\mathbb Z[\omega]/p`$, $`p\le41`$, 4 values of $`k`$ | exact equality, 48/48 |
| Splitting table in §2 | Euler's criterion, $`p\lt 5000`$ | consistent |
| $`S_p`$ identities and identity (4) | exact rational arithmetic, $`p\lt 20000`$ | exact |
| $`1/L(1,\chi_8)=\sqrt2/\ln(1+\sqrt2)`$ | mpmath at 30 digits; partial products to $`10^7`$ | agrees ($`1.60452`$ vs $`1.60456`$) |
| $`C`$ to many digits | two independent evaluations (sieve and analytic tail) | $`1.55520154460172536124629818292`$ |
| Ratio $`=C`$ on real candidates | `analyze_stream.py`, `analyze_enumeration.py` | $`\chi^2=2.9`$ on 8 d.o.f. (stream) |
| Per-prime divisibility for $`p\lt 100`$ | `analyze_enumeration.py` | split primes ($`\pm1\bmod8`$): within $`0.6\%`$ of (3); inert primes: see caveat |

**Caveat on the divisibility check.** The $`z`$-scores printed by `analyze_enumeration.py` treat the candidates as independent Bernoulli samples. Candidates from one
angle and level are not independent, so these $`z`$-scores are indicative only: the sum of squared $`z`$-scores over the 24 primes is 40.4 on 24 degrees of freedom for the
enumeration data (and 52.3 for the gridsynth stream), a mild excess over the naive expectation. For the split primes ($`p\equiv\pm1\bmod8`$, $`p\le97`$) the observed divisibility is within $`0.6\%`$ of (3). For the inert primes ($`p\equiv\pm3\bmod8`$) with $`p\ge43`$ the observed rate is
$`3`$–$`19\%`$ above (3), on only $`240`$–$`800`$ events each (e.g. $`p=59`$: $`+14.5\%`$, $`z=+2.9`$; $`p=83`$: $`+19\%`$, $`z=+2.7`$). In the small-$`k`$ enumeration data ($`k\lt 28`$) all seven inert primes with $`p\ge37`$ lie above the
prediction ($`z`$ up to $`+4.2`$), while for $`k\ge28`$ the mean $`z`$ of the inert primes is $`+0.3`$. We read this as a finite-size effect (the region contains fewer lattice points than $`p^4`$, so equidistribution mod an inert prime of norm
$`p^2`$ cannot hold yet), but we have not proved that. In the gridsynth stream data the inert primes show no excess (mean $`z=-0.1`$). The aggregate prime-rate ratio is insensitive to it, since inert primes
contribute $`O(1/p^2)`$ to $`\ln C`$.
