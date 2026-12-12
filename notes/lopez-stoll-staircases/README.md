# Transcendence and one-sided rational approximation on the López–Stoll staircases

**Elias De Jesús** (ORCID [0009-0007-0190-9143](https://orcid.org/0009-0007-0190-9143))
· 12 December 2026 · 17 pages

**Paper: [`staircase.pdf`](staircase.pdf)** — source: [`staircase.tex`](staircase.tex)

- Published on Hexagon Math on December 12, 2026: [hexagon:2612.01479v1](https://hexagonmath.org/2612.01479v1)
- Zenodo archive of the same version: [10.5281/zenodo.25136860](https://doi.org/10.5281/zenodo.25136860)

This note is a **separate work** from the occupation note in the root of this
repository, with its own identifiers above.

## What it does

López and Stoll (*Integers* **9** (2009), #A13) attached two real devil's staircases to
the 3x+1 conjugacy map: `F` on `(log_3 2, 1]` and `F*` on `(0, log_3 2)`. On p. 158 they
wrote of the first: *"It seems that `F` additionally maps irrationals to transcendental
numbers. We have no proof."*

**Part 1** answers that by identifying both staircases with Hecke–Mahler series,

```
F (x) = -1 - (1/6) H_{1/x-1}(2/3, 2)        x irrational in (log_3 2, 1)
F*(x) =      (1/6) H_x(1/2, 3)              x irrational in (0, log_3 2)
```

where `H_u(z,w) = sum_{n>=1} z^n sum_{1<=j<=floor(nu)} w^j`. In each case the
Hecke–Mahler convergence condition `|z w^u| < 1` is *exactly* the stated interval, and
transcendence at every irrational point is then a specialisation of Loxton and van der
Poorten (1977), Theorem 8. The transcendence input is classical; what the note supplies
is the substitution.

**Part 2** asks how well rationals approach a staircase value *from each side*. For

```
x = [0;4,4,5,4,6,4,7,4,...],   y = F*(x),   D = 1 - x log_2(3) = 0.6260660702896530...
```

the note proves

```
mu_-(y) = infinity        (Liouville from below)
mu_+(y) = 5D = 3.1303303514...   (an exact finite exponent from above)
```

and, more generally, for every irrational `x = [0;a_1,a_2,...]` with all `a_n >= 4`, the
two one-sided exponents are `D` times `1 +` the limit superior of `q_{n+1}/q_n` taken
over the **even**, respectively **odd**, indices.

**Appendix A** reads the same endpoints at the prime 3. The series for `F*(x)` also
converges in `Z_3`; call its 3-adic sum `y_3`. Then one sequence of rationals approximates
both numbers at once, and the determinant of López and Stoll computes the two errors
against each other exactly:

```
v_3(y_3 - r_n) = p_n + p_{n+1} - 1          for every n >= 0
V_n V_{n+1} |r_{n+1} - r_n| |r_{n+1} - r_n|_3 = 1            exactly
V_n V_{n+1} |F*(x) - r_n| |y_3 - r_n|_3   ->  1              at the two limits
```

For the slope of Example 3.2 the even-indexed endpoints approximate `F*(x)` from below to
every exponent *and* `y_3` to every power of their own denominator, so `y_3` is a 3-adic
Liouville number and is transcendental. The appendix is a corollary of the staircase
identities; priority is left open. The question of what the expansion does at a
non-archimedean place was suggested by OpenAI's *Arithmetic tensor geometry* (9 December
2026), which is cited for motivation only and not used.

## Verification

Standard-library Python 3, exact integer and rational arithmetic, no network access.
Each script exits 0 on success and nonzero on any failed check.

```bash
sh scripts/run_all.sh
```

| script | covers | checks |
|---|---|---|
| [`scripts/verify_identities.py`](scripts/verify_identities.py) | the two Hecke–Mahler identities and the hypotheses invoked | 42,559 |
| [`scripts/verify_exponents.py`](scripts/verify_exponents.py) | endpoints, reduced denominators, signs, one-sided exponents, the tables | 329 |
| [`scripts/verify_reflection.py`](scripts/verify_reflection.py) | the Borwein–Borwein identity, the side bookkeeping, and their (1.5) | 87,972 |
| [`scripts/verify_two_places.py`](scripts/verify_two_places.py) | Lemma 3.4, the §5 bounds at `[0;3bar]`, and Appendix A at the prime 3 | 354 |

`scripts/lsmath.py` holds the shared helpers. Expected final line of each script is
`N/N checks passed`.

Where an irrational quantity has to be compared, the scripts use a certified rational
bracket and assert that the bracket decides the comparison; every decision is exact.
The error `|F*(x) - r_n|` of each endpoint is enclosed **independently** of the identity
being tested — from the defining series of `F*` alone, with the precision raised
adaptively — and the enclosure is then tested for containment in `[d_n - d_{n+1}, d_n]`;
each printed exponent is certified to its six displayed decimals from both ends of that
enclosure. Containment at the deepest rows of the two alternating slopes needs a bracket
narrower than `d_{n+2}` and is reported as `INCONCLUSIVE` by default rather than counted
as a pass:

```bash
python3 scripts/verify_exponents.py  --deep    # raises the ceiling; 331/331, none inconclusive
python3 scripts/verify_two_places.py --deep    # likewise; 361/361, none inconclusive
```

`verify_two_places.py` takes nothing on trust from Appendix A: it recomputes `y_3` modulo
`3^700` from the ceiling series, with every ceiling certified by the rational bracket for
`x`, recomputes the endpoints from their own formulas, and compares the two. It exercises
both parities of `n` and includes the hand-checkable row `r_1 = 1/26`. It also rebuilds the
size estimate (9) as an exact rational interval, at `[0;4bar]`-type slopes and at
`[0;3bar]`, where `a_n >= 4` fails but (9) still holds with the same constant `7/2`.

`run_all.sh` invokes all four scripts. The scripts bundled with this version are the ones
the counts above refer to.

## Building the paper

`staircase.tex` is self-contained: pdfLaTeX, standard packages, bibliography inline.
It builds in an empty directory with no `.bib`, `.bbl`, class file, figure, shell escape
or network access.

```bash
pdflatex staircase.tex && pdflatex staircase.tex && pdflatex staircase.tex
```

## Scope

Parts 1 and 2 concern **real** numbers attached to mechanical words. The 2-adic
values `Phi(v)` are different numbers in a different completion of `Q`; nothing here
bears on them, or on the Collatz conjecture. Appendix A adds a 3-adic number `y_3`, which
is likewise a different number in a different completion, and says nothing about `Phi`
or about Collatz either.
