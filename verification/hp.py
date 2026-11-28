"""High-precision evaluation of double eta quotients at CM points.

Complex numbers are pairs of decimal.Decimal; everything uses only the Python
standard library. The Dedekind eta function is evaluated by reducing the argument
with eta(z+t) = e^{pi i t/12} eta(z) and eta(-1/z) = sqrt(-iz) eta(z), then summing
Euler's pentagonal series at the reduced point (where |q| < 0.0044).
"""

from decimal import Decimal, getcontext, localcontext
from fractions import Fraction
from functools import lru_cache
from math import gcd

D0 = Decimal(0)
D1 = Decimal(1)


def set_precision(digits):
    getcontext().prec = digits
    _pi.cache_clear(); _cis_frac.cache_clear(); _eta_reduced.cache_clear(); _sqrt_absD.cache_clear()


@lru_cache(None)
def _pi():
    # Machin: pi = 16 atan(1/5) - 4 atan(1/239)
    with localcontext() as ctx:
        ctx.prec += 10

        def atan_inv(n):
            x = D1 / n; x2 = x * x; term = x; s = x; k = 1
            eps = Decimal(10) ** (-(ctx.prec + 2))
            while abs(term) > eps:
                term *= -x2; k += 2; s += term / k
            return s
        val = 16 * atan_inv(5) - 4 * atan_inv(239)
    return +val


def cmul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def cdiv(a, b):
    d = b[0] * b[0] + b[1] * b[1]
    return ((a[0] * b[0] + a[1] * b[1]) / d, (a[1] * b[0] - a[0] * b[1]) / d)


def cadd(a, b):
    return (a[0] + b[0], a[1] + b[1])


def csub(a, b):
    return (a[0] - b[0], a[1] - b[1])


def cabs(a):
    return (a[0] * a[0] + a[1] * a[1]).sqrt()


def csqrt(a):
    """Principal square root."""
    x, y = a
    r = cabs(a)
    if x >= 0:
        re = ((r + x) / 2).sqrt()
        im = y / (2 * re) if re != 0 else ((r - x) / 2).sqrt()
    else:
        im = ((r - x) / 2).sqrt()
        if y < 0:
            im = -im
        re = y / (2 * im)
    return (re, im)


def _cos_sin(theta):
    """cos and sin of a Decimal with |theta| <= pi (Taylor series)."""
    with localcontext() as ctx:
        ctx.prec += 8
        eps = Decimal(10) ** (-(ctx.prec + 2))
        x2 = theta * theta
        c = D1; s = theta; tc = D1; ts = theta; k = 0
        while True:
            k += 2
            tc = -tc * x2 / (k * (k - 1))
            ts = -ts * x2 / ((k + 1) * k)
            c += tc; s += ts
            if abs(tc) < eps and abs(ts) < eps:
                break
    return (+c, +s)


@lru_cache(None)
def _cis_frac(fr):
    """e^{2 pi i fr} for a Fraction fr."""
    fr = fr - (fr.numerator // fr.denominator)  # into [0,1)
    if fr > Fraction(1, 2):
        fr -= 1
    theta = 2 * _pi() * fr.numerator / fr.denominator
    return _cos_sin(theta)


def cis_frac(fr):
    return _cis_frac(Fraction(fr))


def zeta(n, k=1):
    """e^{2 pi i k/n}."""
    return cis_frac(Fraction(k, n))


@lru_cache(None)
def _sqrt_absD(D):
    return Decimal(-D).sqrt()


def reduce_form(a, b, c):
    """Reduce a positive definite form; return the reduced form (no multiplier)."""
    while True:
        # translate
        t = (a - b) // (2 * a)
        b, c = b + 2 * a * t, a * t * t + b * t + c
        if a > c:
            a, b, c = c, -b, a
            continue
        if a == c and b < 0:
            b = -b
        return a, b, c


@lru_cache(None)
def _eta_reduced(a, b, D):
    """eta((-b + sqrt(D))/(2a)) for a reduced form, by the pentagonal series."""
    s = _sqrt_absD(D)
    y = s / (2 * a)
    pi = _pi()
    x = Fraction(-b, 2 * a)
    # q = e^{2 pi i z} = e^{-2 pi y} e^{2 pi i x}
    mod_q = (-2 * pi * y).exp()
    q = cmul((mod_q, D0), cis_frac(x))
    # prefactor e^{pi i z/12} = e^{-pi y/12} e^{2 pi i x/24}
    pref = cmul(((-pi * y / 12).exp(), D0), cis_frac(x / 24))
    eps = Decimal(10) ** (-(getcontext().prec + 5))
    total = (D1, D0)
    n = 1
    # powers of q by repeated multiplication of exponents
    while True:
        e1 = n * (3 * n - 1) // 2
        e2 = n * (3 * n + 1) // 2
        if mod_q ** e1 < eps:
            break
        t1 = cpow(q, e1)
        t2 = cpow(q, e2)
        term = cadd(t1, t2)
        if n % 2:
            total = csub(total, term)
        else:
            total = cadd(total, term)
        n += 1
    return cmul(pref, total)


def cpow(z, e):
    r = (D1, D0)
    base = z
    while e:
        if e & 1:
            r = cmul(r, base)
        base = cmul(base, base)
        e >>= 1
    return r


def eta_form(a, b, c, D):
    """eta((-b + sqrt(D))/(2a)) for the form [a, b, c] of discriminant D."""
    assert b * b - 4 * a * c == D and a > 0
    s = _sqrt_absD(D)
    factor = (D1, D0)
    shift = 0  # accumulated translation, in units of 1/24 of a turn
    while True:
        t = (a - b) // (2 * a)
        if t:
            shift += t  # eta(z) = e^{pi i t/12} eta(z - t)
            b, c = b + 2 * a * t, a * t * t + b * t + c
        if a > c:
            # eta(z) = eta(-1/z)/sqrt(-iz), z = (-b + i s)/(2a); -iz = (s + i b)/(2a)
            miz = (s / (2 * a), Decimal(b) / (2 * a))
            factor = cdiv(factor, csqrt(miz))
            a, b, c = c, -b, a
            continue
        if a == c and b < 0:
            # z -> -1/z maps the form to itself with b -> -b; |z| = 1 here
            miz = (s / (2 * a), Decimal(b) / (2 * a))
            factor = cdiv(factor, csqrt(miz))
            b = -b
        break
    factor = cmul(factor, cis_frac(Fraction(shift, 24)))
    return cmul(factor, _eta_reduced(a, b, D))


def w_pq(A, B, C, p, q, D):
    """w_{p,q}(tau) with tau = (-B + sqrt(D))/(2A), assuming pq | C."""
    N = p * q
    assert C % N == 0
    num = cmul(eta_form(A * p, B, C // p, D), eta_form(A * q, B, C // q, D))
    den = cmul(eta_form(A, B, C, D), eta_form(A * N, B, C // N, D))
    return cdiv(num, den)
