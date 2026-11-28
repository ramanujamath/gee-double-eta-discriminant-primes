"""Exact polynomial arithmetic over Z and F_p. Polynomials are ascending coefficient lists."""

from fractions import Fraction


def trim(f):
    f = list(f)
    while len(f) > 1 and f[-1] == 0:
        f.pop()
    return f


def mul(f, g):
    out = [0] * (len(f) + len(g) - 1)
    for i, a in enumerate(f):
        if a:
            for j, b in enumerate(g):
                out[i + j] += a * b
    return out


def power(f, m):
    r = [1]
    for _ in range(m):
        r = mul(r, f)
    return r


def deriv(f):
    return [i * f[i] for i in range(1, len(f))] or [0]


def S(f):
    """(-1)^n f(-X)."""
    n = len(f) - 1
    return [((-1) ** (n + i)) * c for i, c in enumerate(f)]


def I(f):
    """c0 X^n f(1/X)."""
    c0 = f[0]
    return [c0 * c for c in reversed(f)]


def transform(f, t):
    g = list(f)
    if t % 2:
        g = S(g)
    if t // 2:
        g = I(g)
    return g


def normal_form(f):
    return min(tuple(transform(f, t)) for t in range(4))


def mth_root(R, m):
    """Monic M in Z[X] with M^m = R, or None."""
    R = trim(R)
    N = len(R) - 1
    if N % m or R[-1] != 1:
        return None
    d = N // m
    # work with reversed series: r(y) = y^N R(1/y) = 1 + ..., want g = r^(1/m)
    r = [Fraction(c) for c in reversed(R)]
    g = [Fraction(1)] + [Fraction(0)] * d
    # g^m = r mod y^{d+1}; solve coefficient by coefficient
    for k in range(1, d + 1):
        # coefficient of y^k in g^m with g_k unknown = m*g_k + (terms from lower)
        g[k] = Fraction(0)
        cur = [Fraction(1)]
        for _ in range(m):
            cur = [sum(cur[i] * g[j - i] for i in range(max(0, j - len(g) + 1), min(j, len(cur) - 1) + 1)) for j in range(k + 1)]
        g[k] = (r[k] - cur[k]) / m
    if any(x.denominator != 1 for x in g):
        return None
    M = [int(x) for x in reversed(g)]
    return M if power(M, m) == R else None


# ---------- F_p arithmetic ----------

def modp(f, p):
    return trim([c % p for c in f])


def divmod_p(f, g, p):
    f = modp(f, p); g = modp(g, p)
    if g == [0]:
        raise ZeroDivisionError
    inv = pow(g[-1], -1, p)
    q = [0] * max(1, len(f) - len(g) + 1)
    f = list(f)
    while len(f) >= len(g) and f != [0]:
        c = f[-1] * inv % p
        k = len(f) - len(g)
        q[k] = c
        for i, b in enumerate(g):
            f[i + k] = (f[i + k] - c * b) % p
        f = trim(f)
        if len(f) < len(g):
            break
    return trim(q), f


def gcd_p(f, g, p):
    f = modp(f, p); g = modp(g, p)
    while g != [0]:
        _, r = divmod_p(f, g, p)
        f, g = g, r
    if f != [0]:
        inv = pow(f[-1], -1, p)
        f = [c * inv % p for c in f]
    return f


def disc_mod_p(f, p):
    """Is p | disc f (f monic)? Equivalent to gcd(f, f') nonconstant mod p."""
    return len(gcd_p(f, deriv(f), p)) > 1


def resultant(f, g):
    """Exact resultant of integer polynomials via the Sylvester matrix (Bareiss)."""
    f = trim(f); g = trim(g)
    m, n = len(f) - 1, len(g) - 1
    size = m + n
    rows = []
    for i in range(n):
        row = [0] * size
        for j, c in enumerate(reversed(f)):
            row[i + j] = c
        rows.append(row)
    for i in range(m):
        row = [0] * size
        for j, c in enumerate(reversed(g)):
            row[i + j] = c
        rows.append(row)
    return bareiss_det(rows)


def bareiss_det(M):
    M = [list(r) for r in M]
    n = len(M)
    sign = 1
    prev = 1
    for k in range(n - 1):
        if M[k][k] == 0:
            for i in range(k + 1, n):
                if M[i][k]:
                    M[k], M[i] = M[i], M[k]
                    sign = -sign
                    break
            else:
                return 0
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                M[i][j] = (M[i][j] * M[k][k] - M[i][k] * M[k][j]) // prev
        prev = M[k][k]
    return sign * M[n - 1][n - 1]


def discriminant(f):
    n = len(f) - 1
    assert f[-1] == 1
    return (-1) ** (n * (n - 1) // 2) * resultant(f, deriv(f))


def factor_small(n, bound=10 ** 6):
    """Trial-division factorization; returns (factors dict, cofactor)."""
    n = abs(n)
    out = {}
    p = 2
    while p * p <= n and p <= bound:
        while n % p == 0:
            out[p] = out.get(p, 0) + 1
            n //= p
        p += 1 if p == 2 else 2
    return out, n


def is_prime(n):
    if n < 2:
        return False
    p = 2
    while p * p <= n:
        if n % p == 0:
            return False
        p += 1
    return True
