"""Exact arithmetic checks for the two-velocity lower bound. Python >= 3.10."""

from fractions import Fraction as Q
from functools import lru_cache
from math import isqrt, comb
from pathlib import Path
import json

target = Q(119, 25)
rhi = Q("4.03558205")
eps = Q(1, 10**8)
speed = ((13 - Q("4.35889895")) / 30, (13 + Q("4.35889894")) / 30)
pi0 = Q("3.14159265")


def constants():
    def arc(x, n):
        return sum((-1) ** i * x ** (2 * i + 1) / (2 * i + 1) for i in range(n))

    assert 16 * arc(Q(1, 5), 10) - 4 * arc(Q(1, 239), 3) > pi0
    s = Q("4.35889894354")
    assert s * s < 19 < (s + Q(1, 10**11)) ** 2
    for h in [s, s + Q(1, 10**11)]:
        assert speed[0] <= (13 - h) / 30 and speed[1] <= (13 + h) / 30
        assert rhi - eps < ((13 + h) / (13 - h)) ** 2 < rhi


@lru_cache(None)
def integral(A, B):
    # Cell average of (A+(1-A) z²)(B+(1-B) z²).
    M = 384
    R = 10**11
    total = 0
    for i in range(M):
        v = Q((i + 1) ** 3 - i**3, 3 * M**2)
        w = Q((i + 1) ** 5 - i**5, 5 * M**4)
        product = A * B * (1 - 2 * v + w) + (A + B) * (v - w) + w
        total += isqrt(product.denominator * R**2 // product.numerator)
    return Q(total, M * R)


def combine(data):
    # First three entries charge H1, H2, V. Last two charge k1,k2.
    loss = [Q(0)] * 5
    weights = [Q(0)] * 4
    benefit = Q(0)
    for i, m, t, weight in data:
        assert i in (0, 1, 2, 3) and m > 0 and weight > 0
        w = Q(weight, 10**9)
        m, t = Q(m), Q(t)
        weights[i] += w
        if i < 2:
            assert t > 0
            A, B = 1 + m + t, Q(1, 2) + m
            loss[i] += w / m
            loss[i + 3] += w / t
        else:
            A = B = 1 + m
            if i == 2:
                assert t == 0
                loss[3] += w / m
            else:
                assert t > 0
                loss[2] += w * (1 + t) / m
                loss[4] += w * (1 + 1 / t) / m
        benefit += 4 * w * pi0 * speed[i % 2] * integral(A, B)
    return benefit, loss, weights


def budget(p, a, b):
    # Endpoint limits for a*r + b/r, r=p/(1-p)
    if p == 0:
        assert b == 0
        return Q(0)
    if p == 1:
        assert a == 0
        return Q(0)
    return a * p / (1 - p) + b * (1 - p) / p


def psd(M):
    a, b, c = M
    return min(a, b) >= 0 and a * b >= c * c


def cleared(x, L):
    # Pack as (upper left, lower right, off diagonal).
    r = x + (1 - x) * rhi
    d = 1 + r
    s = x / d
    t = s / d
    a, b, c = L[:3]
    M = (
        Q(9, 8) - a * (1 - 2 * s + t) - b * r * t - c * x * r,
        Q(9, 8) - a * t - b * (1 - 2 * s + r * t) - c * x * (1 / r + eps),
        -Q(3, 8) - a * (t - s) - b * (r * t - s) + c * x,
    )
    return tuple(h * r * d * d for h in M)


def mix(weights, matrices):
    return tuple(
        sum(w * v for w, v in zip(weights, coords)) for coords in zip(*matrices)
    )


def bernstein(L):
    # Exact interpolation at six nodes. Verify the transformation by evaluation.
    B = [
        [comb(5, j) * Q(i, 5) ** j * (1 - Q(i, 5)) ** (5 - j) for j in range(6)]
        for i in range(6)
    ]
    values = [cleared(Q(i, 5), L) for i in range(6)]
    aug = [row + list(v) for row, v in zip(B, values)]
    for j in range(6):
        aug[j] = [x / aug[j][j] for x in aug[j]]
        for i in range(6):
            if i != j:
                aug[i] = [x - aug[i][j] * y for x, y in zip(aug[i], aug[j])]
    co = [row[6:] for row in aug]
    assert [mix(row, co) for row in B] == values
    return co


def certify(co, k=0):
    if all(psd(v) for v in co):
        return 1, k
    assert k < 12 and psd(co[0]) and psd(co[-1])
    # Bisect in the Bernstein basis.
    left = [co[0]]
    right = [co[-1]]
    while len(co) > 1:
        co = [tuple((x + y) / 2 for x, y in zip(a, b)) for a, b in zip(co, co[1:])]
        left.append(co[0])
        right.append(co[-1])
    m, i = certify(left, k + 1)
    n, j = certify(right[::-1], k + 1)
    return m + n, max(i, j)


def verify(data):
    constants()
    seen = set()

    def visit(path, a, b, h):
        if path not in data:
            assert len(path) < 10 and any(key.startswith(path) for key in data)
            return [
                v
                for i in range(2)
                for j in range(2)
                for v in visit(
                    path + str(2 * i + j), a + i * h / 2, b + j * h / 2, h / 2
                )
            ]
        seen.add(path)
        gain, L, w = combine(data[path])
        assert gain >= target, (path, "gain", float(gain))
        z = max(budget(p, w[0], w[1]) for p in (a, a + h)) + max(
            budget(p, w[2], w[3]) for p in (b, b + h)
        )
        assert z <= Q(3, 2), (path, "coupling")
        assert psd((Q(9, 8) - L[3], Q(9, 8) - L[4], -Q(3, 8))), (path, "conjugate")
        n, k = certify(bernstein(L))
        return [(gain, z, n, k)]

    records = visit("", Q(0), Q(0), Q(1))
    assert set(data) == seen
    print("Ratio leaves, maximum depth:", len(seen), max(map(len, seen)))
    print(
        "Frequency leaves, maximum depth:",
        sum(t[2] for t in records),
        max(t[3] for t in records),
    )
    print("Minimum gain rounded down at 1e-6:", min(t[0] for t in records) * 10**6 // 1)
    print(
        "Maximum coupling charge rounded up at 1e-6:",
        -((-max(t[1] for t in records)) * 10**6 // 1),
    )
    print("Certified J >=", target)


def read():
    return json.loads(
        Path(__file__).with_name("weights.json").read_text(), parse_float=Q
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    verify(read())
