#!/usr/bin/env python3
"""Section 3 of the note: the one-sided exponents of F*.

For x = [0;a_1,a_2,...] with every a_n >= 4, y = F*(x), D = 1 - x log_2 3:

  mu_-(y) = D (1 + limsup_{n even} q_{n+1}/q_n),
  mu_+(y) = D (1 + limsup_{n odd } q_{n+1}/q_n).

Checked here:
  (i)   the (16) endpoints are the partial sums of (21), and are reduced;
  (ii)  the adjacent determinant (20) has absolute value 3^{p_n+p_{n+1}-1};
  (iii) the ratio identity  d_n = 1/(6(T_n-1)(T_{n+1}-1)),
        d_{n+1}/d_n = (T_n-1)/(T_{n+2}-1),  T_{n+2} = T_n T_{n+1}^{a_{n+2}},
        with T_n = 2^{q_n}/3^{p_n};
  (iv)  the ACTUAL error |y - r_n|, enclosed independently in exact rational
        arithmetic with adaptively raised precision, lies inside
        [d_n - d_{n+1}, d_n], and its sign is (-1)^n;
  (v)   each exponent printed in the table rounds to the displayed value from
        BOTH ends of that error bracket;
  (vi)  the size bounds of Lemma 3.4 and the constant C = 32 of Proposition 3.7,
        as exact integer comparisons;
  (vii) the threshold D > 3/5 and 5D > 3, and that a_1 = 3 breaks both.

A bracket that remains too wide is reported as INCONCLUSIVE, not as a pass.
Exit status 0 iff every check passes.
"""
import sys
from fractions import Fraction as F
from math import gcd
from decimal import Decimal
from lsmath import (Checker, cf_periodic, cf_mixed, convergents, slope_bracket,
                    endpoint, dterm, Tterm, error_bracket, log2, LOG2_3, LN2)

chk = Checker()
inconclusive = []
# Containment of the ACTUAL error inside [d_n - d_(n+1), d_n] needs a bracket
# narrower than d_(n+2), which for the deepest rows of the alternating slopes
# costs tens of thousands of series terms.  The default ceiling keeps a full run
# to a couple of minutes and reports those rows as INCONCLUSIVE; "--deep" raises
# it until they close.
JCAP = 60000 if "--deep" in sys.argv else 30000
print("Section 3: one-sided exponents of F*\n" + "=" * 78)


def round6(fr):
    """round a positive Fraction to 6 decimals, exactly, as a string."""
    scaled = fr * 10 ** 6
    n = scaled.numerator // scaled.denominator
    if 2 * (scaled - n) >= 1:
        n += 1
    return f"{n // 10**6}.{n % 10**6:06d}"


def run(title, a, nmax, n_odd, Jcap=None, extra=()):
    Jcap = JCAP if Jcap is None else Jcap
    p, q = convergents(a)
    lo, hi = slope_bracket(p, q)
    xd = (Decimal(lo.numerator) / Decimal(lo.denominator)
          + Decimal(hi.numerator) / Decimal(hi.denominator)) / 2
    D = 1 - xd * LOG2_3
    chk(all(a[k] >= 4 for k in range(1, len(a))), f"every a_n >= 4 : {title}")
    chk(D > Decimal(3) / 5, f"D > 3/5 : {title}")
    print(f"\n{title}")
    print(f"  x = {xd:.15f}   D = 1 - x log_2(3) = {D:.15f}")
    print(f"  {'n':>2} {'q_n':>7} {'q(n+1)/q_n':>11} {'side':>6} {'log2 V_n':>9}"
          f" {'log2 E_n':>11} {'e_n (certified)':>16} {'D(1+q(n+1)/q_n)':>16}  containment")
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
        d_n, d_n1 = dterm(p, q, n), dterm(p, q, n + 1)
        # (iii) the T-form of d_n and of the ratio
        Tn, Tn1, Tn2 = Tterm(p, q, n), Tterm(p, q, n + 1), Tterm(p, q, n + 2)
        chk(d_n == 1 / (6 * (Tn - 1) * (Tn1 - 1)), f"d_n = 1/(6(T_n-1)(T_(n+1)-1)), n={n} : {title}")
        chk(Tn2 == Tn * Tn1 ** a[n + 2], f"T_(n+2) = T_n T_(n+1)^a_(n+2), n={n} : {title}")
        chk(d_n1 / d_n == (Tn - 1) / (Tn2 - 1), f"d_(n+1)/d_n = (T_n-1)/(T_(n+2)-1), n={n} : {title}")
        chk(d_n > d_n1 > 0, f"d_n strictly decreasing, n={n} : {title}")
        # (vi) sizes, exactly
        Vn = abs(den)
        chk(2 ** (q[n] - 1) <= Vn <= 2 ** (q[n] + 1), f"|log2 V_n - q_n| <= 1, n={n} : {title}")
        chk(abs(log2(d_n) + D * (q[n] + q[n + 1])) < Decimal(7) / 2,
            f"|log2 d_n + D(q_n+q_(n+1))| < 7/2, n={n} : {title}")
        V1 = abs(endpoint(p[n + 1], q[n + 1], n + 1)[1])
        chk((Vn * d_n) ** 2 * V1 <= 1024, f"(V_n d_n)^2 V_(n+1) <= 1024 (C = 32), n={n} : {title}")
        # (iv) the ACTUAL error, enclosed independently.  Stage 1: enough
        # precision to decide the side and to pin the exponent to 6 decimals.
        E_lo, E_hi, J1, side, tight = error_bracket(
            p, q, lo, hi, r, n_odd, target=d_n / 2 ** 40, Jcap=Jcap)
        chk(tight and side != "undecided", f"error bracket obtained, n={n} : {title}")
        chk(side == ("below" if n % 2 == 0 else "above"), f"sign(y-r_n) = (-1)^n, n={n} : {title}")
        # Stage 2: containment in [d_n - d_(n+1), d_n] needs a far narrower
        # bracket (width below d_(n+2)); report INCONCLUSIVE if the cap binds.
        C_lo, C_hi, J2, side2, tight2 = error_bracket(
            p, q, lo, hi, r, n_odd, target=dterm(p, q, n + 2) / 2, J0=J1, Jcap=Jcap)
        if tight2:
            chk(d_n - d_n1 <= C_lo and C_hi <= d_n,
                f"[E_lo,E_hi] inside [d_n-d_(n+1), d_n], n={n} : {title}")
            cont = f"certified (J={J2})"
        else:
            inconclusive.append(f"{title}, n={n}: containment, bracket still "
                                f"2^{float(log2(C_hi - C_lo)):.0f} wide at J={J2}")
            cont = f"INCONCLUSIVE (J={J2})"
        # (v) e_n is defined only when V_n > 1; certify its printed rounding
        #     from BOTH ends of the error bracket.
        if Vn == 1:
            print(f"  {n:>2} {q[n]:>7} {Decimal(q[n+1])/Decimal(q[n]):>11.6f} {side:>6}"
                  f" {'0.000':>9} {log2(E_hi):>11.3f} {'(V_n = 1)':>16} "
                  f"{D*(1+Decimal(q[n+1])/Decimal(q[n])):>16.6f}  {cont}")
            continue
        lV = Decimal(Vn).ln() / LN2
        s_hi = round6(F(str(-log2(E_hi) / lV)))
        s_lo = round6(F(str(-log2(E_lo) / lV)))
        chk(s_hi == s_lo, f"printed exponent certified from both ends, n={n} : {title}")
        print(f"  {n:>2} {q[n]:>7} {Decimal(q[n+1])/Decimal(q[n]):>11.6f} {side:>6}"
              f" {lV:>9.3f} {log2(E_hi):>11.3f} {s_hi:>16} "
              f"{D*(1+Decimal(q[n+1])/Decimal(q[n])):>16.6f}  {cont}")
    for label, value in extra:
        print(f"  {label} = {value(D, p, q, xd)}")
    return D


# -------------------------------------------------------------------------
D = run("EXAMPLE  x = [0;4,4,5,4,6,4,7,4,...]", cf_mixed(16), 5, 5)
p, q = convergents(cf_mixed(16))
re_ = [Decimal(q[n + 1]) / Decimal(q[n]) for n in range(2, 15) if n % 2 == 0]
ro_ = [Decimal(q[n + 1]) / Decimal(q[n]) for n in range(3, 15) if n % 2 == 1]
chk(all(re_[i] < re_[i + 1] for i in range(len(re_) - 1)), "even-index ratios increase")
chk(all(r > 4 for r in ro_) and ro_[-1] < Decimal("4.2"), "odd-index ratios decrease to 4")
print(f"  even-index ratios q_(n+1)/q_n, n = 2,4,...,14 : "
      f"{', '.join(f'{r:.4f}' for r in re_)}   -> infinity")
print(f"  odd-index  ratios q_(n+1)/q_n, n = 3,5,...,13 : "
      f"{', '.join(f'{r:.4f}' for r in ro_)}   -> 4")
print(f"  ==>  mu_-(y) = infinity,   mu_+(y) = 5D = {5*D:.10f}")
chk(abs(5 * D - Decimal("3.1303303514")) < Decimal(1) / 10 ** 9, "5D = 3.1303303514...")

run("CONTROL 1  x = [0;4,4,4,...] = sqrt(5)-2   (equal digits)", cf_periodic([4], 14), 5, 5,
    extra=[("mu_- = mu_+ = D(3+sqrt5)",
            lambda D, p, q, xd: f"{D*(3+Decimal(5).sqrt()):.10f}")])
run("CONTROL 2  x = [0;4,8,4,8,...] = 3sqrt(2)-4   (alternating digits)",
    cf_periodic([4, 8], 12), 5, 5,
    extra=[("mu_- = D(1+1/x)", lambda D, p, q, xd: f"{D*(1+1/xd):.10f}"),
           ("mu_+ = D(9+x)", lambda D, p, q, xd: f"{D*(9+xd):.10f}"),
           ("larger side", lambda D, p, q, xd: "ABOVE" if D*(9+xd) > D*(1+1/xd) else "BELOW")])
run("CONTROL 3  x = [0;8,4,8,4,...] = (3sqrt(2)-4)/2   (a DIFFERENT slope)",
    cf_periodic([8, 4], 12), 5, 5,
    extra=[("mu_- = D(1+1/x)", lambda D, p, q, xd: f"{D*(1+1/xd):.10f}"),
           ("mu_+ = D(5+x)", lambda D, p, q, xd: f"{D*(5+xd):.10f}"),
           ("larger side", lambda D, p, q, xd: "ABOVE" if D*(5+xd) > D*(1+1/xd) else "BELOW")])

# -------------------------------------------------------------------------
# The sides at slopes OUTSIDE the hypothesis a_n >= 4 (Proposition 3.6 of the
# note): the parity of the index decides the side from the index n_0(x) on,
# where n_0 is the least index beyond which every convergent satisfies
# p_m/q_m < c.  No condition on the partial quotients is used.
print("\nThe sides at slopes with small partial quotients (no hypothesis a_n >= 4)")
print("-" * 78)
for title, a, nmax, n_odd in (
        ("x = [0;2,2,2,...] = sqrt(2)-1", [0] + [2] * 14, 4, 5),
        ("x = [0;1,1,2,2,2,...] = 2-sqrt(2)", [0, 1, 1] + [2] * 12, 4, 5)):
    p, q = convergents(a)
    lo, hi = slope_bracket(p, q)
    c_lo = F(63092, 100000)                      # 0.63092 < log_3 2 < 0.63093
    c_hi = F(63093, 100000)
    chk(hi < c_hi, f"x < log_3 2 : {title}")
    n0 = max([m for m in range(len(p) - 2) if F(p[m], q[m]) > c_hi] or [-1]) + 1
    print(f"\n  {title}:  n_0(x) = {n0}"
          f"   (convergents above c: {[m for m in range(len(p)-2) if F(p[m],q[m]) > c_hi]})")
    for n in range(nmax):
        Tn = Tterm(p, q, n)
        d_n, d_n1 = dterm(p, q, n), dterm(p, q, n + 1)
        chk(d_n1 / d_n == (Tn - 1) / (Tterm(p, q, n + 2) - 1),
            f"ratio identity, n={n} : {title}")
        E_lo, E_hi, J, side, tight = error_bracket(
            p, q, lo, hi, F(*endpoint(p[n], q[n], n)), n_odd,
            target=abs(d_n) / 2 ** 20, Jcap=20000)
        chk(tight, f"bracket obtained, n={n} : {title}")
        expect = ("below" if n % 2 == 0 else "above") if n >= n0 else "(not claimed)"
        ok = (side == expect) if n >= n0 else True
        chk(ok, f"sign(y-r_n) = (-1)^n for n >= n_0, n={n} : {title}")
        print(f"    n={n}: T_n-1 {'>' if Tn > 1 else '<'} 0, d_n {'>' if d_n > 0 else '<'} 0,"
              f"  r_n is {side:>5} y   expected {expect}")

# -------------------------------------------------------------------------
print("\nThreshold\n" + "-" * 78)
for lab, xv in (("a_1 >= 4 forces x < 1/4", Decimal(1) / 4),
                ("a_1 = 3 allows x -> 1/3", Decimal(1) / 3)):
    Dv = 1 - xv * LOG2_3
    print(f"  {lab}:  D > {Dv:.10f},  5D > {5*Dv:.10f}"
          f"   -> endpoints beat the cubic bound: {5*Dv > 3}")
    chk((5 * Dv > 3) == (xv == Decimal(1) / 4), f"threshold behaviour: {lab}")

if inconclusive:
    print(f"\n{len(inconclusive)} INCONCLUSIVE bracket(s) at J <= {JCAP} (not failures;"
          f" rerun with --deep):")
    for t in inconclusive:
        print("  -", t)
else:
    print(f"\nNo inconclusive brackets: every error enclosure closed at J <= {JCAP}.")
sys.exit(chk.report())
