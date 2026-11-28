"""Theorem 6.1 (the degree-seven descent at D = -935), checked exactly and numerically.

  * (5, 17, 1488) is admissible with correction exponent y = 2, and its ideals lie in the
    order-two classes [5,5,48] and [17,17,18];
  * the class group has exactly four elements of order <= 2 (ambiguous reduced forms),
    so with h = 28 it is C7 x C2 x C2;
  * u = zeta3^2 w_{5,17}(theta+1488) equals minus the reference value of the pair (7, 27),
    and its minimal polynomial P is the catalog polynomial for that pair, with X -> -X;
  * P(X) = X^7 Q(X - 1/X - 2) exactly;
  * Q mod 2 is irreducible (T^128 = T mod f and gcd(f, T^2 - T) = 1);
  * 5 A(T)^2 = d^2 ((T+2)^2 + 4) mod Q;
  * disc Q = -5^9 7^2 11^11 17^3 31^2 = disc F * (5^3 * 7 * 11^4 * 31)^2 with disc F = -935^3;
  * numerically, the conjugates of u for the classes a, c are -1/u and for b it is u;
  * the Legendre symbols and sign factors used in the proof.

Usage: python3 check_descent.py
"""

from decimal import Decimal

import hp
import orbit
import polytools as pt
from common import CERT, catalog_poly, reference_for_pair

Q = [-245, -245, -132, -61, -136, -46, -11, 1]
P = [-1, -25, -163, -466, -678, -573, 73, 797, -73, -573, 678, -466, 163, -25, 1]
A = [-4205670, -1109315, -162702, 19682, -36804, -17470, 1354]
d = 3282125


def poly_sub(f, g):
    n = max(len(f), len(g))
    return pt.trim([(f[i] if i < len(f) else 0) - (g[i] if i < len(g) else 0) for i in range(n)])


def poly_rem(f, g):
    """Remainder of f by monic g over Z."""
    f = list(f)
    while len(f) >= len(g):
        c = f[-1]
        k = len(f) - len(g)
        for i, b in enumerate(g):
            f[i + k] -= c * b
        f = pt.trim(f)
        if f == [0]:
            break
        if len(f) < len(g):
            break
    return f


def main():
    D = -935
    forms = [tuple(f["form"]) for f in CERT[str(D)]["forms"]]
    # admissibility and classes
    p, q, k = 5, 17, 1488
    assert k % 24 == 0 and (k * k - k + (1 - D) // 4) % (p * q) == 0 and ((p - 1) * (q - 1)) % 4 == 0
    assert p % 3 == 2 and q % 3 == 2  # y = 2
    b = 1 - 2 * k
    cls = sorted(orbit.class_index((r, b, (b * b - D) // (4 * r)), forms) for r in (p, q))
    assert [forms[c] for c in cls] == [(5, 5, 48), (17, 17, 18)] and cls == [7, 27]
    amb = [f for f in forms if f[1] == 0 or f[1] == f[0] or f[0] == f[2]]
    assert amb == [(1, 1, 234), (5, 5, 48), (11, 11, 24), (17, 17, 18)]
    # numerical identification
    hp.set_precision(70)
    u = hp.cmul(hp.zeta(3, 2), hp.w_pq(1, b, (b * b - D) // 4, p, q, D))
    pp, _, qq, _, B = reference_for_pair(D, 7, 27)
    alpha = hp.w_pq(1, B, (B * B - D) // 4, pp, qq, D)
    ratio = hp.cdiv(u, alpha)
    assert hp.cabs(hp.cadd(ratio, (Decimal(1), Decimal(0)))) < Decimal("1e-40")
    # the Galois action used in the proof: alpha^sigma_a = alpha^sigma_c = -1/alpha, alpha^sigma_b = alpha
    us = orbit.conjugates(forms, pp, qq, B, D, 0)
    one = (Decimal(1), Decimal(0))
    for idx, target in ((7, -1), (27, -1)):
        prod = hp.cmul(us[idx], us[0])
        assert hp.cabs(hp.csub(prod, (Decimal(target), Decimal(0)))) < Decimal("1e-40"), idx
    assert hp.cabs(hp.csub(us[18], us[0])) < Decimal("1e-40")
    r, t = CERT[str(D)]["map"]["7"][27 - 7]
    assert pt.S(catalog_poly(D, r, t)) == P
    val = (Decimal(0), Decimal(0))
    for cf in reversed(P):
        val = hp.cadd(hp.cmul(val, u), (Decimal(cf), Decimal(0)))
    assert hp.cabs(val) < Decimal("1e-40")
    # P(X) = X^7 Q(X - 1/X - 2): expand sum q_j (X^2 - 2X - 1)^j X^(7-j)
    tot = [0]
    for j, cj in enumerate(Q):
        term = pt.mul(pt.power([-1, -2, 1], j), [0] * (7 - j) + [1])
        tot = poly_sub(tot, [-cj * c for c in term])
    assert tot == P
    # irreducibility mod 2
    f = pt.modp(Q, 2)
    assert f == [1, 1, 0, 1, 0, 0, 1, 1]
    x = [0, 1]
    pw = x
    for _ in range(7):
        pw = pt.divmod_p(pt.mul(pw, pw), f, 2)[1]
    assert pw == [0, 1]
    assert pt.gcd_p(f, [0, 1, 1], 2) == [1]
    # 5 A^2 = d^2 ((T+2)^2 + 4) mod Q
    lhs = [5 * c for c in pt.mul(A, A)]
    rhs = [d * d * c for c in [8, 4, 1]]
    assert poly_rem(poly_sub(lhs, rhs), Q) == [0]
    # discriminants
    dq = pt.discriminant(Q)
    assert dq == -(5 ** 9) * 7 ** 2 * 11 ** 11 * 17 ** 3 * 31 ** 2
    dF = -(935 ** 3)
    assert dq == dF * (5 ** 3 * 7 * 11 ** 4 * 31) ** 2
    # Legendre symbols and signs used in the proof
    assert pow(5, (17 - 1) // 2, 17) == 16 and pow(17 % 5, 2, 5) == 4  # (5/17) = (17/5) = -1
    for (a, c) in [(5, 11), (5, 17), (11, 17)]:
        assert (3 * (a - 1) * (c - 1) // 4) % 2 == 0
    assert 24 // __import__("math").gcd(24, 4 * 16) == 3
    print("Theorem 6.1: admissibility, class group C7 x C2 x C2, u = -(reference for (7,27)), "
          "u^sigma_a = u^sigma_c = -1/u and u^sigma_b = u (numerically), "
          "P = X^7 Q(X-1/X-2), Q irreducible mod 2, the square identity, and "
          "disc Q = disc F * (5^3*7*11^4*31)^2 all check.")


if __name__ == "__main__":
    main()
