#!/usr/bin/env python3
"""Section 4 of the note: the Borwein-Borwein normalisations, and the sides.

With x = [0;4,4,5,4,6,4,7,...],  y = F*(x),  x' = 1/x - 4 = [0;4,5,4,6,4,7,...]:

  (R1)  6y = G_{x',0}(3/16,1/2) = sum_{n>=1} (3/16)^n 2^{-floor(n x')}
            -- multiplier +6 > 0, so the sides are PRESERVED;
  (R2)  F_{x',0}(3/16,1/2) = 3/13 - 6y
            -- multiplier -1 < 0, so the sides are EXCHANGED;
  (R3)  Borwein-Borwein's duality (0.6) at this point;
  (R4)  the reflection test: 3/13 - 6 r_n lies on the side of 3/13 - 6y
        opposite to the side of r_n relative to y, with the same error up to
        the factor 6 and the same denominator up to the factor 13;
  (R5)  Borwein-Borwein (1.5) at gamma = 0: sign(G - G^N) = (-1)^{N+1}, so the
        approximants with N odd lie BELOW G -- these are the ones carrying the
        large partial quotients here, which identifies the infinite side.

Exit status 0 iff every check passes.
"""
import sys
from fractions import Fraction as F
from decimal import Decimal
from lsmath import (Checker, cf_mixed, convergents, slope_bracket, floor_mul,
                    fstar_bracket, endpoint, log2, LN2)

chk = Checker()
print("Section 4: Borwein-Borwein normalisations and the sides\n" + "=" * 70)

a = cf_mixed(16)
p, q = convergents(a)
lo, hi = slope_bracket(p, q)
ylo, yhi = fstar_bracket(p, q, lo, hi, 2600, 5)

ap = [0] + a[2:]                       # x' = {1/x} = [0;a_2,a_3,...]
pp, qq = convergents(ap)
plo, phi_ = slope_bracket(pp, qq)
chk(F(1, 1) / hi - 4 <= phi_ and F(1, 1) / lo - 4 >= plo, "x' = 1/x - 4")
print(f"  x  in [{float(lo):.15f}, {float(hi):.15f}]")
print(f"  x' in [{float(plo):.15f}, {float(phi_):.15f}]   (= 1/x - 4)")

z, w, K = F(3, 16), F(1, 2), 260
tailG = z ** (K + 1) / (1 - z)

# (R1) the identity -------------------------------------------------------
G = sum(z ** n * w ** floor_mul(plo, phi_, n) for n in range(1, K + 1))
chk(G <= 6 * yhi + tailG and G + tailG >= 6 * ylo, "(R1) 6y = G_{x',0}(3/16,1/2)")
print(f"\n(R1)  6y                     in [{float(6*ylo):.28f}, {float(6*yhi):.28f}]")
print(f"      G_(x',0)(3/16,1/2)     in [{float(G):.28f}, {float(G+tailG):.28f}]")

# (R2)+(R3) the F normalisation and the duality ---------------------------
Fp = sum(z ** n * (w ** (floor_mul(plo, phi_, n) + 1) - w) / (w - 1)
         for n in range(1, K + 1))
dual = z * w / ((1 - z) * (1 - w)) - (w / (1 - w)) * G
chk(abs(Fp - dual) < 10 * tailG, "(R3) Borwein-Borwein duality (0.6)")
chk(z * w / ((1 - z) * (1 - w)) == F(3, 13), "(R3) zw/((1-z)(1-w)) = 3/13")
chk(w / (1 - w) == 1, "(R3) w/(1-w) = 1 at w = 1/2")
u_lo, u_hi = F(3, 13) - 6 * yhi, F(3, 13) - 6 * ylo
chk(Fp <= u_hi + tailG and Fp + tailG >= u_lo, "(R2) F_{x',0}(3/16,1/2) = 3/13 - 6y")
print(f"(R2)  F_(x',0)(3/16,1/2)     in [{float(Fp):.28f}, {float(Fp+tailG):.28f}]")
print(f"      3/13 - 6y              in [{float(u_lo):.28f}, {float(u_hi):.28f}]")

# (R4) the reflection test ------------------------------------------------
print(f"\n(R4)  {'n':>2} {'r_n vs y':>9} {'6 r_n vs G':>11} {'3/13-6r_n vs u':>15}"
      f" {'log2 V_n':>9} {'log2 den':>9}")
for n in range(1, 5):
    num, den = endpoint(p[n], q[n], n)
    r = F(num, den)
    below_y, above_y = r < ylo, r > yhi
    chk(below_y or above_y, f"(R4) side of r_n resolved, n={n}")
    chk(below_y if n % 2 == 0 else above_y, f"(R4) r_n side = (-1)^n, n={n}")
    g_n = 6 * r
    below_G, above_G = g_n < 6 * ylo, g_n > 6 * yhi
    chk(below_G == below_y and above_G == above_y, f"(R4) +6 PRESERVES the side, n={n}")
    refl = F(3, 13) - 6 * r
    below_u, above_u = refl < u_lo, refl > u_hi
    chk(below_u or above_u, f"(R4) side of reflection resolved, n={n}")
    chk(above_u if below_y else below_u, f"(R4) -1 EXCHANGES the side, n={n}")
    chk(min(abs(refl - u_lo), abs(refl - u_hi)) == 6 * min(abs(r - ylo), abs(r - yhi)),
        f"(R4) |u - refl| = 6|y - r_n| exactly, n={n}")
    chk((13 * abs(den)) % refl.denominator == 0, f"(R4) den(refl) divides 13 V_n, n={n}")
    lV = Decimal(abs(den)).ln() / LN2
    ld = Decimal(refl.denominator).ln() / LN2 if refl.denominator > 1 else Decimal(0)
    print(f"      {n:>2} {('below' if below_y else 'above'):>9}"
          f" {('below' if below_G else 'above'):>11}"
          f" {('below' if below_u else 'above'):>15} {lV:>9.3f} {ld:>9.3f}")

# (R5) Borwein-Borwein (1.5): the sign of G - G^N -------------------------
# B_N > 0 and  B_N G - A_N = z^{q_N} sum_{n>=1} z^n w^{p_N + floor(n x')}
#                                      (w^{Delta_n} - 1),   Delta_n in {0, sign(eps_N)},
# eps_N := q_N x' - p_N.  Since 0 < w < 1, every nonzero term has the sign of
# -eps_N, so sign(G - G^N) = -sign(eps_N) = (-1)^{N+1}.  This is exactly the
# signed expansion (1.5) of Borwein-Borwein at gamma = 0, where
# t*_N = q_N + q_{N+1} and s*_N = p_N + p_{N+1}.
print(f"\n(R5)  Borwein-Borwein (1.5) at gamma = 0, via sign(eps_N), eps_N = q_N x' - p_N")
print(f"      {'N':>2} {'q_N':>7} {'a_(N+1)':>8} {'sign eps_N':>11} {'n_N':>10}"
      f" {'sign(G-G^N)':>12} {'(-1)^(N+1)':>11}")
for N in range(1, 7):
    qN, pN = qq[N], pp[N]
    # sign(eps_N) = sign(q_N x' - p_N), decided exactly by the bracket
    e_lo, e_hi = qN * plo - pN, qN * phi_ - pN
    chk(e_lo * e_hi > 0, f"(R5) sign(eps_N) resolved at N={N}")
    se = 1 if e_lo > 0 else -1
    chk(se == (-1) ** N, f"(R5) sign(eps_N) = (-1)^N at N={N}")
    # Delta_n in {0, sign(eps_N)}, and at most one n <= q_{N+1} is nonzero
    # (Borwein-Borwein p. 299, from their Lemma A2.1).
    nz = []
    for n in range(1, qq[N + 1] + 1):
        d = floor_mul(plo, phi_, n + qN) - pN - floor_mul(plo, phi_, n)
        chk(d == 0 or d == se, f"(R5) Delta_n in {{0, sign eps_N}} at N={N}, n={n}")
        if d:
            nz.append(n)
    chk(len(nz) <= 1, f"(R5) at most one n <= q_(N+1) with Delta_n != 0, N={N}")
    s_GN = -se                                   # sign(G - G^N)
    chk(s_GN == (-1) ** (N + 1), f"(R5) sign(G-G^N) = (-1)^(N+1) at N={N}")
    print(f"      {N:>2} {qN:>7} {ap[N+1] if N+1 < len(ap) else '-':>8} {se:>11}"
          f" {(str(nz[0]) if nz else '-'):>10} {'+ (below)' if s_GN > 0 else '- (above)':>12}"
          f" {(-1)**(N+1):>11}")
# independent cross-check against the numeric bracket, where it resolves
for N in (1, 2, 3):
    A_N = sum(z ** n * w ** floor_mul(plo, phi_, n) for n in range(1, qq[N] + 1))
    GN = A_N / (1 - z ** qq[N] * w ** pp[N])
    s = 1 if GN < 6 * ylo else (-1 if GN > 6 * yhi else 0)
    chk(s == (-1) ** (N + 1), f"(R5) numeric cross-check at N={N}")
print("      N odd  ->  G^N lies BELOW G.  The large partial quotients of x' sit at")
print("      even index, i.e. at odd N, so the Liouville approximants are BELOW:")
print("      Borwein-Borwein (1.5) identifies the infinite side in the G normalisation.")

sys.exit(chk.report())
