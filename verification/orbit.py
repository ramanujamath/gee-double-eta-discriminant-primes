"""Reference values, N-systems and integral orbit polynomials (Appendix C.2)."""

from decimal import Decimal
from fractions import Fraction
from math import gcd

import hp
from hp import cmul, D0, D1


def reduced_forms(D):
    """All reduced primitive positive definite forms of discriminant D, sorted as in the tables."""
    out = []
    a = 1
    while 3 * a * a <= -D:
        for b in range(-a + 1, a + 1):
            if (b * b - D) % (4 * a):
                continue
            c = (b * b - D) // (4 * a)
            if c < a:
                continue
            if a == c and b < 0:
                continue
            if gcd(gcd(a, b), c) != 1:
                continue
            out.append((a, b, c))
        a += 1
    out.sort()
    return out


def class_index(form, table):
    return table.index(hp.reduce_form(*form))


def choose_B(p, bp, q, bq, D):
    N = p * q
    r = ((bq - bp) // 2) * pow(p, -1, q) % q
    B = bp + 2 * p * r
    assert (B - bp) % (2 * p) == 0 and (B - bq) % (2 * q) == 0
    while gcd((B * B - D) // (4 * N), N) != 1:
        B += 2 * N
    assert (B * B - D) % (4 * N) == 0
    return B


def n_system(forms, N, B, D, coprime_to):
    """The N-system of Appendix C.2: one form [A, B_i, C_i] per class, B_i = B mod 2N."""
    out = []
    for (a, b, c) in forms:
        v = 0
        while gcd(a + b * v + c * v * v, coprime_to) != 1:
            v += 1
        A = a + b * v + c * v * v
        bprime = b + 2 * c * v
        t = ((B - bprime) // 2) * pow(A, -1, N) % N
        Bi = bprime + 2 * A * t
        assert (Bi * Bi - D) % (4 * A) == 0
        Ci = (Bi * Bi - D) // (4 * A)
        assert (Bi - B) % (2 * N) == 0 and Ci % N == 0 and gcd(A, N) == 1
        out.append((A, Bi, Ci))
    return out


def conjugates(forms, p, q, B, D, e=0):
    N = p * q
    sysm = n_system(forms, N, B, D, 3 * N if e else N)
    us = []
    for (A, Bi, Ci) in sysm:
        w = hp.w_pq(A, Bi, Ci, p, q, D)
        if e:
            w = cmul(hp.zeta(3, e * (A % 3)), w)
        us.append(w)
    return us


def poly_from_roots(roots):
    P = [(D1, D0)]  # ascending coefficients
    for r in roots:
        new = [(D0, D0)] * (len(P) + 1)
        for i, c in enumerate(P):
            new[i + 1] = hp.cadd(new[i + 1], c)
            new[i] = hp.csub(new[i], cmul(c, r))
        P = new
    return P


def integral_orbit_polynomial(us):
    """R = P * conj(P) rounded to integers, with the worst rounding error."""
    P = poly_from_roots(us)
    Pbar = [(c[0], -c[1]) for c in P]
    n = len(P)
    R = []
    worst = D0
    for k in range(2 * n - 1):
        s = (D0, D0)
        for i in range(max(0, k - n + 1), min(k, n - 1) + 1):
            s = hp.cadd(s, cmul(P[i], Pbar[k - i]))
        ri = int(s[0].to_integral_value())
        err = max(abs(s[0] - ri), abs(s[1]))
        worst = max(worst, err)
        R.append(ri)
    return R, worst


def separation(us):
    m = None
    for i in range(len(us)):
        for j in range(i):
            d = hp.cabs(hp.csub(us[i], us[j]))
            m = d if m is None or d < m else m
    return m
