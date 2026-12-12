#!/usr/bin/env python3
"""Section 3 of the note: the one-sided exponents of F*.

For x = [0;a_1,a_2,...] with every a_n >= 4, y = F*(x), D = 1 - x log_2 3:

  mu_-(y) = D (1 + limsup_{n even} q_{n+1}/q_n),
  mu_+(y) = D (1 + limsup_{n odd } q_{n+1}/q_n).

Checked here, in exact arithmetic:
  (i)   the (16) endpoints are the partial sums of (21), and are reduced;
  (ii)  the adjacent determinant (20) has absolute value 3^{p_n+p_{n+1}-1};
  (iii) sign(y - r_n) = (-1)^n, i.e. EVEN endpoints below y, ODD above,
        tested against an independently computed bracket for F*(x);
  (iv)  the enclosure d_n - d_{n+1} <= |y - r_n| <= d_n;
  (v)   the measured one-sided exponents against D(1 + q_{n+1}/q_n);
  (vi)  the threshold D > 3/5 and 5D > 3, and that a_1 = 3 would break both.

Exit status 0 iff every check passes.
"""
import sys
from fractions import Fraction as F
from math import gcd
from decimal import Decimal
from lsmath import (Checker, cf_periodic, cf_mixed, convergents, slope_bracket,
                    endpoint, dterm, fstar_bracket, log2, LOG2_3, LN2)

chk = Checker()
print("Section 3: one-sided exponents of F*\n" + "=" * 70)


def run(title, a, nmax, J, n_odd, extra=()):
    p, q = convergents(a)
    lo, hi = slope_bracket(p, q)
    xd = (Decimal(lo.numerator) / Decimal(lo.denominator)
          + Decimal(hi.numerator) / Decimal(hi.denominator)) / 2
    D = 1 - xd * LOG2_3
    chk(all(a[k] >= 4 for k in range(1, len(a))), f"every a_n >= 4 : {title}")
    chk(D > Decimal(3) / 5, f"D > 3/5 : {title}")
    ylo, yhi = fstar_bracket(p, q, lo, hi, J, n_odd)
    print(f"\n{title}")
    print(f"  x = {xd:.15f}   D = 1 - x log_2(3) = {D:.15f}")
    print(f"  {'n':>2} {'q_n':>7} {'q(n+1)/q_n':>11} {'side':>6} {'log2 V_n':>9}"
          f" {'log2|y-r_n|':>12} {'e_n':>10} {'D(1+q(n+1)/q_n)':>16}")
    S, prev = F(0), None
    for n in range(nmax):
        if n > 0:
            S += (-1) ** (n - 1) * dterm(p, q, n - 1)
        num, den = endpoint(p[n], q[n], n)
        r = F(num, den)
        chk(S == r, f"(21) partial sum = (16) endpoint, n={n} : {title}")
        chk(gcd(abs(num), abs(den)) == 1, f"endpoint reduced, n={n} : {title}")
        chk(den % 3 != 0, f"3 does not divide V_n, n={n} : {title}")
        if prev is not None:
            chk(abs(num * prev[1] - prev[0] * den) == 3 ** (p[n] + p[n - 1] - 1),
                f"(20) |determinant| = 3^(p_n+p_(n-1)-1), n={n} : {title}")
        prev = (num, den)
        below, above = r < ylo, r > yhi
        chk(below or above, f"side resolved by the bracket, n={n} : {title}")
        chk(below if n % 2 == 0 else above, f"sign(y-r_n) = (-1)^n, n={n} : {title}")
        d_n, d_n1 = dterm(p, q, n), dterm(p, q, n + 1)
        chk(d_n > d_n1 > 0, f"d_n strictly decreasing, n={n} : {title}")
        e_lo = min(abs(ylo - r), abs(yhi - r))
        e_hi = max(abs(ylo - r), abs(yhi - r))
        chk(e_lo <= d_n and e_hi >= d_n - d_n1,
            f"enclosure d_n-d_(n+1) <= |y-r_n| <= d_n, n={n} : {title}")
        chk(abs(log2(d_n) + D * (q[n] + q[n + 1])) < Decimal(7) / 2,
            f"|log2 d_n + D(q_n+q_(n+1))| < 7/2, n={n} : {title}")
        # |log_2 V_n - q_n| <= 1, as an exact integer comparison
        Vn = abs(den)
        chk(2 ** (q[n] - 1) <= Vn <= 2 ** (q[n] + 1),
            f"|log2 V_n - q_n| <= 1, n={n} : {title}")
        # the key step of the cubic separation, exactly:
        #   V_n E_n <= 32 V_(n+1)^(-1/2)   <=>   (V_n d_n)^2 V_(n+1) <= 1024
        V1 = abs(endpoint(p[n + 1], q[n + 1], n + 1)[1])
        chk((Vn * d_n) ** 2 * V1 <= 1024,
            f"(V_n d_n)^2 V_(n+1) <= 1024, i.e. C = 32 works, n={n} : {title}")
        lV = Decimal(Vn).ln() / LN2
        if abs(den) > 1:
            en = -log2(d_n) / lV
            print(f"  {n:>2} {q[n]:>7} {Decimal(q[n+1])/Decimal(q[n]):>11.6f}"
                  f" {'below' if below else 'above':>6} {lV:>9.3f} {log2(d_n):>12.3f}"
                  f" {en:>10.6f} {D*(1+Decimal(q[n+1])/Decimal(q[n])):>16.6f}")
    for label, value in extra:
        print(f"  {label} = {value(D, p, q, xd)}")
    return D


# -------------------------------------------------------------------------
# 3a.  The headline example, stated before the general theorem.
# -------------------------------------------------------------------------
D = run("EXAMPLE  x = [0;4,4,5,4,6,4,7,4,...]", cf_mixed(16), 5, 2600, 5)
p, q = convergents(cf_mixed(16))
ratios_even = [Decimal(q[n + 1]) / Decimal(q[n]) for n in range(2, 15) if n % 2 == 0]
ratios_odd = [Decimal(q[n + 1]) / Decimal(q[n]) for n in range(3, 15) if n % 2 == 1]
chk(all(ratios_even[i] < ratios_even[i + 1] for i in range(len(ratios_even) - 1)),
    "even-index ratios increase without bound")
chk(all(r > 4 for r in ratios_odd) and ratios_odd[-1] < Decimal("4.2"),
    "odd-index ratios decrease to 4")
print(f"  even-index ratios q_(n+1)/q_n, n = 2,4,...,14 : "
      f"{', '.join(f'{r:.4f}' for r in ratios_even)}   -> infinity")
print(f"  odd-index  ratios q_(n+1)/q_n, n = 3,5,...,13 : "
      f"{', '.join(f'{r:.4f}' for r in ratios_odd)}   -> 4")
print(f"  ==>  mu_-(y) = infinity,   mu_+(y) = 5D = {5*D:.10f}")
chk(abs(5 * D - Decimal("3.1303303514")) < Decimal(1) / 10 ** 9, "5D = 3.1303303514...")

# -------------------------------------------------------------------------
# 3b.  The periodic controls.
# -------------------------------------------------------------------------
run("CONTROL 1  x = [0;4,4,4,...] = sqrt(5)-2   (equal digits)",
    cf_periodic([4], 14), 5, 2200, 5,
    extra=[("mu_- = mu_+ = D(3+sqrt5)",
            lambda D, p, q, xd: f"{D*(3+Decimal(5).sqrt()):.10f}")])

run("CONTROL 2  x = [0;4,8,4,8,...] = 3sqrt(2)-4   (alternating digits)",
    cf_periodic([4, 8], 12), 5, 2200, 5,
    extra=[("mu_- = D(1+1/x)", lambda D, p, q, xd: f"{D*(1+1/xd):.10f}"),
           ("mu_+ = D(9+x)", lambda D, p, q, xd: f"{D*(9+xd):.10f}"),
           ("larger side", lambda D, p, q, xd:
            "ABOVE" if D * (9 + xd) > D * (1 + 1 / xd) else "BELOW")])

run("CONTROL 3  x = [0;8,4,8,4,...] = (3sqrt(2)-4)/2   (a DIFFERENT slope)",
    cf_periodic([8, 4], 12), 5, 2200, 5,
    extra=[("mu_- = D(1+1/x)", lambda D, p, q, xd: f"{D*(1+1/xd):.10f}"),
           ("mu_+ = D(5+x)", lambda D, p, q, xd: f"{D*(5+xd):.10f}"),
           ("larger side", lambda D, p, q, xd:
            "ABOVE" if D * (5 + xd) > D * (1 + 1 / xd) else "BELOW")])

# -------------------------------------------------------------------------
# 3c.  The threshold:  a_n >= 4  <=>  D > 3/5  <=>  5D > 3  (and a_1 = 3 fails).
# -------------------------------------------------------------------------
print("\nThreshold (Section 3.6 of the note)\n" + "-" * 70)
for lab, xv in (("a_1 >= 4 forces x < 1/4", Decimal(1) / 4),
                ("a_1 = 3 allows x -> 1/3", Decimal(1) / 3)):
    Dv = 1 - xv * LOG2_3
    print(f"  {lab}:  D > {Dv:.10f},  5D > {5*Dv:.10f}"
          f"   -> endpoints beat the cubic bound: {5*Dv > 3}")
    chk((5 * Dv > 3) == (xv == Decimal(1) / 4), f"threshold behaviour: {lab}")

sys.exit(chk.report())
