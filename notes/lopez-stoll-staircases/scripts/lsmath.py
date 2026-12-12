"""Shared exact-arithmetic helpers for the Lopez-Stoll staircase note.

Standard library only.  Every decision is an exact integer or Fraction
comparison; Decimal is used for printing and for the certified brackets that
bound irrational quantities, never for a yes/no test.

Notation follows the note:
  x = [0;a_1,a_2,...] irrational,  convergents p_n/q_n from p_0/q_0 = 0/1,
  c = log_3 2,  D = 1 - x log_2 3,  H_n = 2^{q_n} - 3^{p_n},
  r_n = P'_n/V_n the corrected endpoints of Lopez-Stoll (15)-(16),
  d_n = 3^{p_n+p_{n+1}-1} / (2 H_n H_{n+1}).
"""
import sys
from fractions import Fraction as F
from math import isqrt, gcd
from decimal import Decimal, getcontext

sys.set_int_max_str_digits(10_000_000)
getcontext().prec = 60
LN2 = Decimal(2).ln()
LOG2_3 = Decimal(3).ln() / LN2


class Checker:
    def __init__(self):
        self.n = 0
        self.failed = []

    def __call__(self, cond, label):
        self.n += 1
        if not cond:
            self.failed.append(label)
            print("   FAIL", label)
        return cond

    def report(self):
        if self.failed:
            print(f"\n{len(self.failed)} of {self.n} checks FAILED:")
            for f in self.failed:
                print("  -", f)
            return 1
        print(f"\n{self.n}/{self.n} checks passed")
        return 0


# ----------------------------------------------------------------- slopes ---
def cf_periodic(period, length):
    """[0; period repeated] as a_0=0, a_1, a_2, ... of the given length."""
    return [0] + [period[(k - 1) % len(period)] for k in range(1, length + 1)]


def cf_mixed(length):
    """x = [0;4,4,5,4,6,4,7,4,...]: a_1 = 4, a_n = 4 (n even), (n+7)/2 (n odd >= 3)."""
    a = [0, 4]
    for n in range(2, length + 1):
        a.append(4 if n % 2 == 0 else (n + 7) // 2)
    return a


def convergents(a):
    """p, q with p[0]/q[0] = 0/1 and p[1]/q[1] = 1/a_1."""
    p, q = [0, 1], [1, a[1]]
    for k in range(2, len(a)):
        p.append(a[k] * p[-1] + p[-2])
        q.append(a[k] * q[-1] + q[-2])
    return p, q


def slope_bracket(p, q):
    """x lies strictly between the last two convergents; returns (lo, hi)."""
    u, v = F(p[-2], q[-2]), F(p[-1], q[-1])
    return (u, v) if u < v else (v, u)


def floor_mul(lo, hi, k):
    """floor(k*x) for x in (lo,hi), certified: asserts the bracket decides it."""
    a = (k * lo.numerator) // lo.denominator
    b = (k * hi.numerator) // hi.denominator
    assert a == b, f"floor({k}*x) not determined by the bracket"
    return a


def floor_div(lo, hi, k):
    """floor(k/x) for x in (lo,hi), certified."""
    a = (k * hi.denominator) // hi.numerator
    b = (k * lo.denominator) // lo.numerator
    assert a == b, f"floor({k}/x) not determined by the bracket"
    return a


def ceil_div(lo, hi, k):
    """ceil(k/x) = floor(k/x)+1 for irrational x."""
    return floor_div(lo, hi, k) + 1


# ------------------------------------------------- words, phi, endpoints ----
def christoffel(p, q):
    """Period of the UPPER mechanical word of slope p/q: ceil((j+1)p/q)-ceil(jp/q)."""
    return [(-((-(j + 1) * p) // q)) - (-((-j * p) // q)) for j in range(q)]


def phi(word):
    """Halbeisen-Hungerbuehler phi: phi(eps)=0, phi(w0)=phi(w), phi(w1)=3phi(w)+2^|w|."""
    v = 0
    for i, ch in enumerate(word):
        if ch == 1:
            v = 3 * v + 2 ** i
    return v


def endpoint(pn, qn, n):
    """Lopez-Stoll (16): (numerator, denominator) of r_n, as displayed."""
    f = 0 if pn == 0 else phi(christoffel(pn, qn))
    H = 2 ** qn - 3 ** pn
    if n % 2 == 0:
        return f, H
    return 2 * f - 3 ** (pn - 1), 2 * H


def dterm(p, q, n):
    """d_n = 3^{p_n+p_{n+1}-1} / (2 H_n H_{n+1}) > 0."""
    return F(3 ** (p[n] + p[n + 1] - 1),
             2 * (2 ** q[n] - 3 ** p[n]) * (2 ** q[n + 1] - 3 ** p[n + 1]))


# ------------------------------------------------ the value F*(x) itself ----
def fstar_bracket(p, q, lo, hi, J, n_odd):
    """Certified bracket for F*(x) = sum_{j>=1} 3^{j-1} 2^{-ceil(j/x)}.

    The tail is majorised by (1/3) sum_{j>J} (3*2^{-A})^j with A = q_m/p_m <= 1/x
    taken at an odd index m (where p_m/q_m > x), so 2^{-ceil(j/x)} <= 2^{-jA}.
    """
    A = F(q[n_odd], p[n_odd])
    assert hi <= F(p[n_odd], q[n_odd]), "A = q_m/p_m <= 1/x needs an odd index m"
    num, den = A.numerator, A.denominator
    lo_i, hi_i, SC = 1, 10 ** 7, 10 ** 7
    while lo_i < hi_i:                       # minimal rho = k/SC with rho^den 2^num >= 3^den
        mid = (lo_i + hi_i) // 2
        if mid ** den * 2 ** num >= 3 ** den * SC ** den:
            hi_i = mid
        else:
            lo_i = mid + 1
    rho = F(lo_i, SC)
    assert rho < 1, "rho = 3*2^{-A} must be < 1"
    M = ceil_div(lo, hi, J)
    total = sum(3 ** (j - 1) * 2 ** (M - ceil_div(lo, hi, j)) for j in range(1, J + 1))
    val = F(total, 2 ** M)
    tail = F(1, 3) * rho ** (J + 1) / (1 - rho)
    return val, val + tail


def log2(fr):
    """log_2 of a positive Fraction, as a Decimal."""
    return (Decimal(fr.numerator).ln() - Decimal(fr.denominator).ln()) / LN2


def Tterm(p, q, n):
    """T_n = 2^{q_n} / 3^{p_n}; note H_n = 3^{p_n}(T_n - 1) and
       d_n = 1 / (6 (T_n - 1)(T_{n+1} - 1))."""
    return F(2 ** q[n], 3 ** p[n])


def error_bracket(p, q, lo, hi, r, n_odd, target, J0=400, Jcap=30000):
    """Exact rational enclosure of the ACTUAL error |F*(x) - r|, computed from
    the defining series of F*(x) alone and never from the d_n identity.

    The precision J is doubled until the enclosure decides the side of r and is
    narrower than `target`, or until the cap Jcap is reached.  Returns
    (E_lo, E_hi, J, side, tight) with side in {"below", "above", "undecided"}
    -- "below" meaning r < F*(x) -- and tight = (E_hi - E_lo <= target).
    """
    J = J0
    while True:
        ylo, yhi = fstar_bracket(p, q, lo, hi, J, n_odd)
        if r < ylo:
            E_lo, E_hi, side = ylo - r, yhi - r, "below"
        elif r > yhi:
            E_lo, E_hi, side = r - yhi, r - ylo, "above"
        else:
            E_lo = E_hi = None
            side = "undecided"
        if side != "undecided" and E_hi - E_lo <= target:
            return E_lo, E_hi, J, side, True
        if J >= Jcap:
            return E_lo, E_hi, J, side, False
        J = min(2 * J, Jcap)
