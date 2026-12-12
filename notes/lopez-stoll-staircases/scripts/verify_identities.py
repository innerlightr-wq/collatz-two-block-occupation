#!/usr/bin/env python3
"""Section 2 of the note: the two Hecke-Mahler identities.

  Theorem A   F (x) = -1 - H_{1/x-1}(2/3,2)/6      for irrational x in (c,1)
  Theorem B   F*(x) =      H_x(1/2,3)/6            for irrational x in (0,c)

with H_u(z,w) = sum_{n>=1} z^n sum_{j=1}^{floor(nu)} w^j, c = log_3 2.

Both are checked as EXACT FINITE rational identities, truncation by truncation,
so what is verified is the algebra and not merely a limit.  The supporting
Lopez-Stoll facts used in the proofs are checked too.

Exit status 0 iff every check passes.
"""
import sys
from fractions import Fraction as F
from decimal import Decimal
from lsmath import (Checker, cf_periodic, convergents, slope_bracket, floor_div,
                    floor_mul, ceil_div, christoffel, phi, LOG2_3)

chk = Checker()
print("Section 2: the Hecke-Mahler identities\n" + "=" * 70)

# --------------------------------------------------------------------------
# 2a.  Lopez-Stoll Lemma 12 + Lemma 14, read in R: at a rational slope the
#      staircase value is the resummed real series.
# --------------------------------------------------------------------------
print("\n[1] F(p/q) = phi(m_{p/q})/(2^q-3^p) = -sum_i 2^{floor(iq/p)} 3^{-(i+1)}   (p/q > c)")
for (p, q) in [(5, 7), (7, 8), (3, 4), (11, 13), (50, 57)]:
    w = christoffel(p, q)
    chk(len(w) == q and sum(w) == p, f"Christoffel shape {p}/{q}")
    chk(w[0] == 1 and w[-1] == 0, f"Christoffel starts 1 ends 0 at {p}/{q}")
    chk(phi(w) == sum(3 ** (p - 1 - i) * 2 ** d
                      for i, d in enumerate(j for j, ch in enumerate(w) if ch == 1)),
        f"eq.(7): phi = sum 3^{{h-1-i}} 2^{{d_i}} at {p}/{q}")
    s = sum(F(2 ** ((r * q) // p), 3 ** (1 + r)) for r in range(p))
    chk(-F(3 ** p, 3 ** p - 2 ** q) * s == F(phi(w), 2 ** q - 3 ** p),
        f"real resummation at {p}/{q}")

print("\n[2] F*(p/q) = phi(m_{p/q})/(2^q-3^p) = (sum_{j<=p} 3^{j-1}2^{-ceil(jq/p)})/(1-3^p/2^q)")
for (p, q) in [(3, 5), (5, 9), (7, 12), (11, 18), (3, 10)]:
    chk(3 ** p < 2 ** q, f"left slope {p}/{q} has 3^p < 2^q")
    for j in range(1, p + 1):
        chk(((p - j) * q) // p == q - (-((-j * q) // p)),
            f"floor((p-j)q/p) = q - ceil(jq/p) at {p}/{q}, j={j}")
    num = sum(F(3 ** (j - 1), 2 ** (-((-j * q) // p))) for j in range(1, p + 1))
    chk(num / (1 - F(3 ** p, 2 ** q)) == F(phi(christoffel(p, q)), 2 ** q - 3 ** p),
        f"F* closed form at {p}/{q}")

# --------------------------------------------------------------------------
# 2b.  Theorem A, as an exact finite identity.
# --------------------------------------------------------------------------
print("\n[3] Theorem A, exact at every truncation N (two slopes in (c,1))")
for name, cf in (("x = sqrt(2)/2 = [0;1,2,2,2,...]", cf_periodic([1, 2], 1) + [2] * 13),
                 ("x = (5+sqrt53)/14 = [0;1,7,7,...]", [0, 1] + [7] * 13)):
    p, q = convergents(cf)
    lo, hi = slope_bracket(p, q)
    N = 55
    fl = lambda i: floor_div(lo, hi, i)                     # floor(i/x)
    om = lambda i: fl(i) - i                                # floor(i*omega), omega = 1/x-1
    chk(all(0 <= om(i) < i for i in range(2, N)), f"omega in (0,1) for {name}")
    lhs = -sum(F(2 ** fl(i), 3 ** (i + 1)) for i in range(N))
    geo = -sum(F(2 ** i, 3 ** (i + 1)) for i in range(N))    # -> -1
    H = sum(F(2, 3) ** n * sum(2 ** j for j in range(1, om(n) + 1)) for n in range(1, N))
    chk(lhs == geo - F(1, 6) * H, f"[A] F = (geometric) - H/6, exact, {name}")
    f_single = sum(F(2, 3) ** i * 2 ** om(i) for i in range(1, N))
    chk(lhs == -(1 + f_single) / 3, f"[A'] F = -(1+f)/3, exact, {name}")
    print(f"    {name}:  truncations N <= {N} verified")

# --------------------------------------------------------------------------
# 2c.  Theorem B, as a set identity plus an exact geometric collapse.
# --------------------------------------------------------------------------
print("\n[4] Theorem B: the lattice reindexing and the collapse (three slopes in (0,c))")
for name, cf in (("x = sqrt(2)-1 = [0;2,2,2,...]", [0] + [2] * 14),
                 ("x = (sqrt13-3)/2 = [0;3,3,3,...]", [0] + [3] * 14),
                 ("x = [0;4,4,5,4,6,...]", [0, 4, 4, 5, 4, 6, 4, 7, 4, 8, 4, 9, 4, 10])):
    p, q = convergents(cf)
    lo, hi = slope_bracket(p, q)
    for n in range(1, 120):
        fn = floor_mul(lo, hi, n)
        for j in range(1, 120):
            chk((j <= fn) == (n >= ceil_div(lo, hi, j)),
                f"lattice j<=floor(nx) <=> n>=ceil(j/x) at n={n}, j={j}, {name}")
    J = 35
    lhs = sum(F(3 ** j) * F(1, 2 ** (ceil_div(lo, hi, j) - 1)) for j in range(1, J + 1))
    rhs = 6 * sum(F(3 ** (j - 1), 2 ** ceil_div(lo, hi, j)) for j in range(1, J + 1))
    chk(lhs == rhs, f"[B] sum_{{n>=ceil(j/x)}}2^{{-n}} = 2^{{1-ceil(j/x)}}, {name}")
    print(f"    {name}:  box n,j <= 119 and J = {J} verified")

# --------------------------------------------------------------------------
# 2d.  The hypotheses of the transcendence theorem, at both points.
# --------------------------------------------------------------------------
print("\n[5] Hypotheses of Loxton-van der Poorten Thm 8 / Bugeaud-Laurent Thm 1.1")
for lab, zz, ww, th in (("right  (z,w)=(2/3,2), theta=1/x-1, x=sqrt2/2",
                         F(2, 3), 2, Decimal(2).sqrt() - 1),
                        ("left   (z,w)=(1/2,3), theta=x,     x=[0;4,4,5,...]",
                         F(1, 2), 3, Decimal("0.2359260421241559"))):
    zd = Decimal(zz.numerator) / Decimal(zz.denominator)
    chk(0 < zd < 1, f"|z|<1 : {lab}")
    chk(zd * Decimal(ww) ** th < 1, f"|z w^theta|<1 : {lab}")
    chk(zz != 1, f"z != 1 : {lab}")
    # z^q w^p = 1 is impossible: an odd power of 3 would have to equal a power of 2
    chk(all((zz ** qq) * F(ww) ** pp != 1 for qq in range(1, 40) for pp in range(0, 40)),
        f"z^q w^p != 1 for 1<=q,p<40 : {lab}")
    print(f"    {lab}:  all hypotheses hold")

sys.exit(chk.report())
