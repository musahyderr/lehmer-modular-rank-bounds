"""Exact finite certificates for Paper 1. Run with python3 verify.py."""

if not __debug__:
    raise RuntimeError("Assertions required. Disable Python optimization.")

# Theorem B: integer Horner bounds and scaled logarithms.
# Python 3.8 or later. All divisions below are integer floors.
from math import comb

rows = [
    (39, [1, -7, 13, -7, 1]),
    (44, [1, -7, 14, -8, 1]),
    (25, [1, -6, 9, -3]),
    (13, [1, -6, 9, -1]),
    (136, [1, -5, 6, -1]),
    (24, [1, -4, 2]),
    (188, [1, -3, 1]),
    (83, [1, -2]),
    (520, [1, -1]),
    (615, [1, 0]),
]


def partial(r, s):
    return sum(2000000 * r**i // (i * s**i) for i in range(1, 12, 2))


def log_upper(u, v):
    # An upper bound for 10^6 log(u/v), u and v positive.
    k = u.bit_length() - v.bit_length()
    u <<= max(0, -k)
    v <<= max(0, k)
    if u < v:
        u *= 2
        k -= 1
    if not v <= u < 2 * v:
        raise ArithmeticError
    return k * (693148 if k >= 0 else 693147) + partial(u - v, u + v) + 7


def passes(j, n):
    D, a, b = 2**n, 16 * j, 16 * (j + 1)
    total = 0
    for weight, poly in rows:
        lo = hi = scale = 1
        for c in poly[1:]:
            scale *= D
            lo, hi = (min(lo * a, lo * b) + c * scale, max(hi * a, hi * b) + c * scale)
        u = max(10000 * abs(lo), 10000 * abs(hi), scale)
        total += weight * log_upper(u, 10000 * scale)
    return total * D < 10**6 * (1000 * a - 1760 * D)


def cover_integer(j, n):
    if passes(j, n):
        return 1, n
    if n >= 15:
        raise ArithmeticError((j, n))
    left, p = cover_integer(2 * j, n + 1)
    right, q = cover_integer(2 * j + 1, n + 1)
    return left + right, max(p, q)


count = 1 + sum(
    comb(7, a) * comb(7 - a, b) * comb(j - 1, a - 1) * comb(j - 1, b - 1)
    for j in range(1, 5)
    for a in range(1, j + 1)
    for b in range(1, j + 1)
)
peak = max(
    sum(i * abs(c) * 49**i * 4 ** (4 - i) for i, c in enumerate(poly[::-1]))
    for w, poly in rows
)

assert sum(w for w, a in rows) == 1687 and count == 12559 and peak == 34042456
assert all(w > 0 and a[0] == 1 and 1 <= len(a) - 1 <= 4 for w, a in rows)
assert cover_integer(0, 0) == (1321, 15)
print("B: 1321 intervals, depth 15, support 12559, scaled peak 34042456")

# Theorem B8: rational bounds. W rows are (descending coefficients, weight).
# Q is ascending, in powers of t/16, scaled by 10^11.
from fractions import Fraction as R
from math import factorial as f

W, Q = (
    [
        ((2, -38, 297, -1249, 3093, -4627, 4119, -2068, 526, -51), 21851852),
        ((1, -16, 99, -307, 513, -459, 206, -42, 3), 25369646),
        ((2, -4, 1), 65114760),
        ((2, -11, 18, -9, 1), 14566982),
        ((1, -12, 51, -98, 87, -31, 3), 15309371),
        ((1, -17, 114, -391, 741, -782, 442, -123, 13), 261730),
        ((1, -18, 134, -538, 1272, -1813, 1530, -719, 165, -13), 33314767),
        ((1, -12, 55, -119, 122, -52, 7), 2500494),
        ((1, -12, 52, -103, 96, -38, 5), 89242363),
        ((1, -11, 39, -54, 27, -4), 3104860),
        ((1, -15, 89, -269, 445, -402, 187, -40, 3), 88415279),
        ((3, -40, 217, -619, 1002, -927, 470, -118, 11), 21265508),
        ((2, -16, 44, -50, 22, -3), 25081860),
        ((1, -15, 86, -244, 363, -270, 82, -4, -1), 19735109),
        ((2, -29, 169, -514, 884, -869, 470, -127, 13), 117170942),
        ((1, -5, 6, -1), 462711891),
        ((1, -3, 1), 1383755150),
        ((1, -10, 32, -41, 20, -3), 247266898),
        ((1, -12, 58, -146, 205, -156, 56, -7), 1113121),
        ((1, -6, 10, -4), 114779009),
        ((1, -1), 5380758729),
        ((1, -2), 1049915620),
        ((1, -5, 6, 0, -1), 134068793),
        ((1, -9, 26, -29, 11, -1), 50758200),
        ((2, -17, 50, -60, 26, -3), 8137244),
        ((1, -13, 61, -133, 142, -71, 15, -1), 698220),
        ((1, -7, 13, -7, 1), 254568790),
        ((1, -6, 9, -3), 369162812),
    ],
    [
        20374619789,
        -3646118178693,
        49702478906153,
        -259541740661418,
        720862435051777,
        -1109518114516033,
        886125535210156,
        -283735845308522,
    ],
)
assert sum(w for g, w in W) == 10**10 and all(w > 0 for g, w in W)
assert max(len(g) - 1 for g, w in W) == 9 and sum(map(abs, Q)) < 34000 * 10**11
assert (
    max(sum(abs(v) * 16**i for i, v in enumerate(g[::-1])) for g, w in W) < 5 * 10**11
)
lo = 2 * sum(R(1, i * 3**i) for i in range(1, 24, 2))
tail = R(2, 25 * 3**25) * R(9, 8)
assert R(693147180559, 10**12) < lo < lo + tail < R(693147180560, 10**12)
assert tail < R(1, 10**12)
assert (
    sum(
        R(w, 10**10 * (len(g) - 1))
        * sum(i * abs(v) * 16**i for i, v in enumerate(g[::-1]))
        for g, w in W
    )
    < 1800000000
)


def logupper(y):
    k = y.numerator.bit_length() - y.denominator.bit_length()
    if y < R(2) ** k:
        k -= 1
    h = y / R(2) ** k
    assert 1 <= h < 2
    z = (h - 1) / (h + 1)
    return (
        k * R(693147180560 if k >= 0 else 693147180559, 10**12)
        + 2 * sum(z**i / i for i in range(1, 24, 2))
        + R(1, 10**12)
    )


def check(m, h):
    """Enclose the difference from below on m+h*u for -1 <= u <= 1."""

    def expand(a):
        b = [R(0)]
        for c in a:
            b = [c] + [h * t for t in b]
            for j in range(len(b) - 1):
                b[j] += b[j + 1] * m / h
        return b[0], b[1], sum(map(abs, b[2:]))

    v, d, r = expand([R(c, 10**11 * 16**i) for i, c in enumerate(Q)][::-1])
    v -= r
    for g, w in W:
        a, b, c = expand(g)
        if a < 0:
            a, b = -a, -b
        if a <= abs(b) + c:
            a, b, c = a + abs(b) + c, 0, 0
        a += R(1, 2**15)
        u = R(w, 10**10 * (len(g) - 1))
        v -= u * (logupper(a) + c / a)
        d -= u * b / a
    return v > abs(d)


def cover(m, h):
    if check(m, h):
        return 1
    assert h > R(1, 2**24)
    return cover(m - h / 2, h / 2) + cover(m + h / 2, h / 2)


def coeff(key):
    """Case W coefficient indexed by the absolute frequencies."""
    a = [R(1)] + [0] * 7
    for t in key + [0] * (8 - len(key)):
        a = [
            sum(a[i - j] * R(1, f(j) * f(j + t)) for j in range(i + 1))
            for i in range(8)
        ]
    b = sum(key) // 2
    return sum(a[i - b] * f(i) ** 2 * R(Q[i], 10**11 * 64**i) for i in range(b, 8))


patterns = [
    [],
    [4, 2, 2],
    [2] * 6,
    [4, 2, 2, 2, 2],
    [4, 2, 4, 2],
    [6, 2, 2, 2],
    [6, 4, 2],
]
# Enumerate the two partitions of equal mass after cancellation.
from itertools import combinations_with_replacement as cwr


def parts(j):
    return [a for s in range(1, j + 1) for a in cwr(range(1, j + 1), s) if sum(a) == j]


possible = {
    tuple(sorted(2 * x for x in a + b))
    for j in [2, 3]
    for a, b in cwr(parts(j), 2)
    if a != b or (j == 3 and len(a) > 1)
}
assert possible == {tuple(sorted(k)) for k in patterns[1:]}
v = [coeff(a) for a in patterns]
assert max(v[3:]) < 0 and min(v[1:3]) > 0
assert v[0] + 12 * v[1] + 56 * v[2] < -R(1, 10000)
assert len(W) == 28 and len(Q) == 8 and all(len(g) >= 2 for g, w in W)
leaves = cover(R(8), R(8))
assert leaves == 294
print("B8 W: 294 intervals, sign average < -1/10000")
# Symmetric support. Use the same interval verifier with a quartic.
from itertools import combinations_with_replacement

Q = [
    v * 16**i
    for i, v in enumerate(
        [-115550000000, 99797800000, -13530457000, 947793500, -24809490]
    )
]
W = [([1, 0], 5267000000), ([1, -1], 3069000000), ([1, -3, 1], 1664000000)]
assert sum(w for g, w in W) == 10**10 and sum(map(abs, Q)) < 34000 * 10**11
assert max(len(g) - 1 for g, w in W) <= 9
assert (
    max(sum(abs(v) * 16**i for i, v in enumerate(g[::-1])) for g, w in W) < 5 * 10**11
)
assert all(w > 0 for g, w in W)
assert (
    sum(
        R(w, 10**10 * (len(g) - 1))
        * sum(i * abs(v) * 16**i for i, v in enumerate(g[::-1]))
        for g, w in W
    )
    < 1800000000
)


def symmetric(key):
    a = [R(1)] + [0] * 4
    for t in key:
        a = [
            sum(a[i - j] * R(1, f(j) * f(j + 2 * t)) for j in range(i + 1))
            for i in range(5)
        ]
    b = sum(key)
    return sum(a[i - b] * f(2 * i) * R(Q[i], 10**11 * 64**i) for i in range(b, 5))


patterns_R = []
for k in combinations_with_replacement(range(5), 4):
    if sum(k) <= 4 and sum(k) % 2 == 0:
        patterns_R.append(k)
        assert symmetric(k) < 0
assert len(patterns_R) == 8
assert symmetric([0] * 4) < -R(1, 1000)
assert len(W) == 3 and len(Q) == 5 and all(len(g) >= 2 for g, w in W)
leaves = cover(R(8), R(8))
assert leaves == 50
print("B8 R: 50 intervals, sign average < -1/1000")

x = R(1, 10**20)
assert (R(1, 11440**2) - 72 * x) ** 2 > 49 * 36 * x
assert R(1, 11440**2) > 72 * x
assert 34000**2 * 49 * 14 * x < R(9, 10**5) ** 2
assert 4 * x * (9 + 1800000000 * 2**15) < R(3, 10**6)
assert 1 - 2 * x > R(8, 9) + 16 * 53 * R(1, 10**10) + 64 * x
assert 36 * x <= R(1, 10**12)
assert R(3, 10**6) + R(9, 10**5) < R(1, 10000)
print("B8 at 10^-20 passed")
