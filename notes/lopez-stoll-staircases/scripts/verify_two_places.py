"""Lemma 3.4 and Appendix A: the same endpoints at the real place and at 3.

Standard library only.  Every decision is an exact integer, Fraction or modular
comparison; Decimal is used only to print.

Nothing is taken on trust from the identity being tested.  y_3 is recomputed
from the ceiling series of Definition A.1,

    y_3 = sum_{j>=1} 3^(j-1) 2^(-ceil(j/x))   in Z_3,

with every ceiling certified by an exact rational bracket for x (ceil_div
asserts that the bracket decides it), and the endpoints r_n are recomputed from
their own rational formulas, Lopez-Stoll (15)-(16).  The two are then compared
modulo 3^J.  The real error |F*(x) - r_n| is enclosed from the defining series
of F* alone, never from the d_n identity.

Sections:
  1  Lemma 3.4 -- the exact identity (10) as an integer identity; the ranges of
     delta_m = q_m - log_2 H_m; and the enclosure (9) rebuilt from those ranges
     as an exact rational interval, uniformly in n and in the two sharper cases.
  2  Appendix A -- v_3(y_3 - r_n) = p_n + p_(n+1) - 1, at both parities of n,
     against y_3 recomputed from the ceiling series.
  3  Appendix A -- the exact product identity at consecutive endpoints.
  4  Appendix A -- the product at the two limits, inside [1 - d_(n+1)/d_n, 1].
  5  Example A.4 -- the hand-checkable row r_1 = 1/26, which agrees with y_3
     modulo 81 and differs modulo 243.
  6  The step that identifies the 3-adic limit: ceil(j q_n/p_n) = ceil(j/x).
"""
import sys
sys.path.insert(0, ".")
from fractions import Fraction as F
from decimal import Decimal
from lsmath import (Checker, cf_mixed, cf_periodic, convergents, slope_bracket,
                    ceil_div, endpoint, dterm, error_bracket, log2)

chk = Checker()
DEEP = "--deep" in sys.argv
JCAP = 30000 if DEEP else 4000
inconclusive = []
print("Lemma 3.4 and Appendix A: the endpoints at the real place and at 3")
print("=" * 78)

# Certified rational bracket for log_2 3, decided by integer comparison.
L_LO, L_HI = F(1054, 665), F(485, 306)
chk(3 ** 665 > 2 ** 1054, "log_2 3 > 1054/665   (3^665 > 2^1054)")
chk(3 ** 306 < 2 ** 485, "log_2 3 < 485/306    (3^306 < 2^485)")


def v3_mod(z, J):
    """3-adic valuation of z mod 3^J; None means 'at least J'."""
    z %= 3 ** J
    if z == 0:
        return None
    k = 0
    while z % 3 == 0:
        z //= 3
        k += 1
    return k


def interval_mul(u, v):
    """Product of two exact rational intervals."""
    c = [u[0] * v[0], u[0] * v[1], u[1] * v[0], u[1] * v[1]]
    return min(c), max(c)


def y3_mod(p, q, lo, hi, J):
    """y_3 modulo 3^J, from the ceiling series, with certified ceilings."""
    M = 3 ** J
    tot = 0
    for j in range(1, J + 1):
        c = ceil_div(lo, hi, j)                 # asserts the bracket decides it
        tot = (tot + 3 ** (j - 1) * pow(pow(2, c, M), -1, M)) % M
    return tot


# (title, partial quotients, largest n, 3-adic precision J, odd index for the
# real tail majorant -- kept small, since its cost grows with p_{n_odd}).
SLOPES = (("x = [0;4,4,5,4,6,4,7,4,...]   (the slope of Example 3.2)",
           cf_mixed(30), 4, 700, 3),
          ("x = [0;4bar] = sqrt(5)-2", cf_periodic([4], 30), 4, 700, 3),
          ("x = [0;4,8bar] = 3sqrt(2)-4", cf_periodic([4, 8], 30), 3, 700, 3))

for title, a, NMAX, J, n_odd in SLOPES:
    p, q = convergents(a)
    lo, hi = slope_bracket(p, q)
    M3 = 3 ** J
    print(f"\n{title}\n" + "-" * 78)
    chk(all(a[k] >= 4 for k in range(1, len(a))), f"every a_n >= 4 : {title}")
    chk(hi <= F(p[n_odd], q[n_odd]), f"odd index {n_odd} is above x : {title}")

    # ------------------------------------------------- 1. Lemma 3.4 --------
    for n in range(0, NMAX + 2):
        Hn = 2 ** q[n] - 3 ** p[n]
        Hm = 2 ** q[n + 1] - 3 ** p[n + 1]
        chk(dterm(p, q, n) * 2 * Hn * Hm == 3 ** (p[n] + p[n + 1] - 1),
            f"(10) exactly: 2 H_n H_(n+1) d_n = 3^(p_n+p_(n+1)-1), n={n} : {title}")
        chk(Hn % 3 != 0, f"3 does not divide H_n, n={n} : {title}")
        if n == 0:
            chk(Hn == 1 and q[0] == 1, f"delta_0 = 1 exactly : {title}")
        else:
            # delta_m in [0,1/3]  <=>  H <= 2^q  and  H^3 >= 2^(3q-1)
            chk(Hn <= 2 ** q[n] and Hn ** 3 >= 2 ** (3 * q[n] - 1),
                f"delta_n in [0,1/3], n={n} : {title}")

    print("   (9) rebuilt from the proof's own ranges, as an exact interval:")
    for n in range(0, NMAX + 1):
        S, Q = p[n] + p[n + 1], q[n] + q[n + 1]
        # E = (S - xQ) log_2 3, with x in (lo,hi) and log_2 3 in (L_LO,L_HI)
        E = interval_mul((S - hi * Q, S - lo * Q), (L_LO, L_HI))
        dlo, dhi = (F(1), F(4, 3)) if n == 0 else (F(0), F(2, 3))
        tot = (F(-1) + dlo - L_HI + E[0], F(-1) + dhi - L_LO + E[1])
        chk(F(-339, 100) <= tot[0] and tot[1] <= F(-45, 100),
            f"(9) in [-3.39,-0.45] uniformly, n={n} : {title}")
        chk(abs(tot[0]) < F(11, 4) and abs(tot[1]) < F(11, 4),
            f"|(9)| < 11/4, n={n} : {title}")
        chk(abs(tot[0]) < F(7, 2) and abs(tot[1]) < F(7, 2),
            f"|(9)| < 7/2, n={n} : {title}")
        if n >= 1:
            chk(F(-271, 100) <= tot[0] and tot[1] <= F(-179, 100),
                f"(9) in [-2.71,-1.79] for n>=1, n={n} : {title}")
        else:
            chk(F(-208, 100) <= tot[0] and tot[1] <= F(-76, 100),
                f"(9) in [-2.08,-0.76] for n=0 : {title}")
        print(f"     n={n}: log2 d_n + D(q_n+q_(n+1)) in "
              f"[{float(tot[0]):+.4f}, {float(tot[1]):+.4f}]")

    # ------------------------------- 2.-5. the prime 3 and the two places --
    y3 = y3_mod(p, q, lo, hi, J)
    print(f"   y_3 mod 3^{J} recomputed from the ceiling series "
          f"(j = 1..{J}, every ceiling certified)")
    parities = set()
    print("   n | v_3(y_3-r_n)   p_n+p_(n+1)-1 |  product at the limits")
    for n in range(0, NMAX + 1):
        Pn, Vn = endpoint(p[n], q[n], n)
        Pm, Vm = endpoint(p[n + 1], q[n + 1], n + 1)
        Mn = p[n] + p[n + 1] - 1
        chk(Vn % 3 != 0, f"3 does not divide V_n, n={n} : {title}")
        chk(J > Mn, f"J exceeds the predicted valuation, n={n} : {title}")

        # 2. the valuation, against y_3 from the ceiling series
        got = v3_mod(y3 - Pn * pow(Vn % M3, -1, M3), J)
        chk(got == Mn, f"v_3(y_3-r_n) = p_n+p_(n+1)-1 = {Mn}, n={n} : {title}")
        parities.add(n % 2)

        # 2b. the strict increase of the valuations, and (21) at the prime 3
        chk(p[n + 2] - p[n] == a[n + 2] * p[n + 1],
            f"M_(n+1)-M_n = a_(n+2) p_(n+1) > 0, n={n} : {title}")
        alt = sum((-1) ** j * dterm(p, q, j) for j in range(0, n + 1))
        chk((alt.numerator * pow(alt.denominator % M3, -1, M3) - Pm
             * pow(Vm % M3, -1, M3)) % M3 == 0,
            f"(8): sum_(j<=n) (-1)^j d_j = r_(n+1) in Z_3, n={n} : {title}")

        # 3. the exact product identity at consecutive endpoints
        diff = F(Pm, Vm) - F(Pn, Vn)
        chk(abs(diff) == dterm(p, q, n), f"|r_(n+1)-r_n| = d_n, n={n} : {title}")
        chk(v3_mod(diff.numerator, J) == Mn and diff.denominator % 3 != 0,
            f"v_3(r_(n+1)-r_n) = {Mn}, n={n} : {title}")
        chk(F(Vn * Vm) * abs(diff) * F(1, 3 ** Mn) == 1,
            f"V_n V_(n+1) |r_(n+1)-r_n| |r_(n+1)-r_n|_3 = 1 exactly, n={n} : {title}")

        # 4. the product at the two limits, from an independent real enclosure
        d_n, d_n1 = dterm(p, q, n), dterm(p, q, n + 1)
        target = dterm(p, q, n + 2) / 2 if DEEP else d_n / 2 ** 20
        E_lo, E_hi, Jr, side, tight = error_bracket(
            p, q, lo, hi, F(Pn, Vn), n_odd, target=target, Jcap=JCAP)
        chk(tight and side != "undecided",
            f"real error bracket obtained, n={n} : {title}")
        chk(side == ("below" if n % 2 == 0 else "above"),
            f"sign(F*(x)-r_n) = (-1)^n, n={n} : {title}")
        k_lo = F(Vn * Vm) * E_lo * F(1, 3 ** Mn)
        k_hi = F(Vn * Vm) * E_hi * F(1, 3 ** Mn)
        w = k_hi - k_lo                     # resolution of the enclosure itself
        win = 1 - d_n1 / d_n                # the proved window is [win, 1]
        # The enclosed product must sit in the proved window, widened only by
        # the resolution of the enclosure.  This is falsifiable at any width.
        chk(win - w <= k_lo and k_hi <= 1 + w,
            f"V_nV_(n+1)|F*-r_n||y_3-r_n|_3 in [1-d_(n+1)/d_n, 1] to within the "
            f"bracket, n={n} : {title}")
        # Strict containment in [1-d_(n+1)/d_n, 1] needs a bracket narrower
        # than that window and landing inside it.  Where the resolution does
        # not decide it, the row is reported INCONCLUSIVE, never as a pass.
        if win <= k_lo and k_hi <= 1:
            chk(True, f"containment in [1-d_(n+1)/d_n, 1] certified, n={n} : {title}")
            how = "strict"
        else:
            inconclusive.append(f"{title}, n={n}: strict containment, bracket "
                                f"still 2^{float(log2(w)):.0f} wide at J={Jr}")
            how = f"to 2^{float(log2(w)):.0f}"
        print(f"   {n} | {str(got):>11}   {Mn:>13} |  "
              f"[{float(k_lo):.9f}, {float(k_hi):.9f}]  "
              f"window [{float(win):.9f}, 1]  {how:>10}  (J={Jr})")
    chk(parities == {0, 1}, f"both parities of n exercised : {title}")

    # 5. the hand-checkable case
    P1, V1 = endpoint(p[1], q[1], 1)
    r1 = F(P1, V1)
    pred1 = p[1] + p[2] - 1
    res = (y3 - P1 * pow(V1 % M3, -1, M3)) % M3
    print(f"   r_1 = {r1}   predicted v_3(y_3-r_1) = {pred1}")
    if q[1] == 4 and a[2] == 4:
        chk(r1 == F(1, 26), f"r_1 = 1/26 : {title}")
        chk(pred1 == 4, f"p_1+p_2-1 = 4 : {title}")
        chk(res % 81 == 0, f"y_3 = r_1 mod 81 : {title}")
        chk(res % 243 != 0, f"y_3 != r_1 mod 243 : {title}")
        print(f"     y_3 = r_1 mod 81 (both are {y3 % 81} mod 81), "
              f"and y_3 != r_1 mod 243")
    else:
        chk(res % 3 ** pred1 == 0 and res % 3 ** (pred1 + 1) != 0,
            f"y_3 = r_1 mod 3^{pred1} but not mod 3^{pred1+1} : {title}")
        print(f"     a_2 = {a[2]} here, so the agreement runs to 3^{pred1}, "
              f"not 3^4")

    # 6. the ceilings of a convergent (the step that identifies the limit)
    for n in range(1, NMAX + 2):
        pn, qn = p[n], q[n]
        if pn < 2:
            continue
        bad = [j for j in range(1, pn) if -((-j * qn) // pn) != ceil_div(lo, hi, j)]
        chk(not bad, f"ceil(j q_n/p_n) = ceil(j/x) for 1<=j<p_n, n={n} : {title}")
        endsame = (-((-pn * qn) // pn)) == ceil_div(lo, hi, pn)
        chk(endsame == (n % 2 == 0),
            f"the two ceilings differ at j=p_n exactly for n odd, n={n} : {title}")
    print("   ceil(j q_n/p_n) = ceil(j/x) for every 1 <= j < p_n, "
          "and differs at j = p_n exactly for n odd")

# ---------------------------------------------------------------------------
# 7. The bounds retained in section 5, at x = [0;3bar], where a_n >= 4 fails.
#    They rest on Proposition 3.6 (slope-free) and on the estimate (9), and the
#    point is that (9) survives here with the SAME constant 7/2.
# ---------------------------------------------------------------------------
print("\nSection 5: the retained bounds at x = [0;3bar]  (a_n >= 4 fails here)")
print("-" * 78)
a = cf_periodic([3], 20)
p, q = convergents(a)
lo, hi = slope_bracket(p, q)
C_HI = F(63093, 100000)                     # 0.63092 < log_3 2 < 0.63093
chk(all(F(p[m], q[m]) <= F(1, 3) for m in range(1, 12)),
    "every p_n/q_n <= 1/3 at [0;3bar]")
chk(F(1, 3) < C_HI, "1/3 < log_3 2, so n_0(x) = 0 there")
# delta_m <= 17/25 for m >= 1:  H^25 >= 2^(25 q - 17)
for m in range(1, 10):
    H = 2 ** q[m] - 3 ** p[m]
    chk(H <= 2 ** q[m] and H ** 25 >= 2 ** (25 * q[m] - 17),
        f"delta_m in [0,17/25] at [0;3bar], m={m}")
    chk(H % 3 != 0, f"3 does not divide H_m at [0;3bar], m={m}")
for n in range(0, 8):
    S, Q = p[n] + p[n + 1], q[n] + q[n + 1]
    E = interval_mul((S - hi * Q, S - lo * Q), (L_LO, L_HI))
    dlo, dhi = (F(1), F(1) + F(17, 25)) if n == 0 else (F(0), F(34, 25))
    tot = (F(-1) + dlo - L_HI + E[0], F(-1) + dhi - L_LO + E[1])
    chk(abs(tot[0]) < F(7, 2) and abs(tot[1]) < F(7, 2),
        f"(9) holds with the same 7/2 at [0;3bar], n={n}")
    chk(F(-328, 100) <= tot[0] and tot[1] <= F(-21, 100),
        f"(9) in [-3.28,-0.21] at [0;3bar], n={n}")
    chk(dterm(p, q, n + 1) < dterm(p, q, n),
        f"d_(n+1) < d_n at [0;3bar], n={n}")
    if n < 4:
        print(f"     n={n}: log2 d_n + D(q_n+q_(n+1)) in "
              f"[{float(tot[0]):+.4f}, {float(tot[1]):+.4f}]")
print("   so the lower bound mu_pm >= D(1+lambda) keeps both of its inputs here;")
print("   Proposition 3.11 is what fails, needing D >= 3/5 and q_(n+1) >= 4 q_n.")

print()
if inconclusive:
    print("INCONCLUSIVE (not counted as passes); close them with --deep:")
    for s in inconclusive:
        print("  -", s)
else:
    print("No inconclusive rows: every containment closed.")
sys.exit(chk.report())
