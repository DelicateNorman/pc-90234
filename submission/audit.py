"""Independent sign, integration, cost and root-count cross-checks."""

import json
from pathlib import Path
from fractions import Fraction as Q
from functools import lru_cache
import numpy as np
from sympy import Poly, symbols, oo
from math import pi, sqrt

z, w = np.polynomial.legendre.leggauss(100)
theta = (1 + z)[None, :] * pi / 4
Z = z[:, None] ** 2
X = (1 - Z) * np.cos(theta) ** 2
Y = (1 - Z) * np.sin(theta) ** 2


@lru_cache(None)
def mean(i, m, t):
    if i < 2:
        D = float(m) * (1 - Z) + float(t) * X + 0.5 + 0.5 * (1 - Y)
    else:
        D = 1 + float(m) * (1 - Z) + 0 * X
    return np.sum(w[:, None] * w[None, :] / D) / 4


def alternative_check():
    data = json.loads(
        Path(__file__).with_name("weights.json").read_text(), parse_float=Q
    )
    # Variable v=c1² eta²/xi² in [0,infinity). Use different reciprocal enclosure.
    v = symbols("v")
    f = Poly(1 + v, v)
    g = Poly(1 + Q("4.03558205") * v, v)
    h = Poly(1 + Q("4.03558204") * v, v)
    D = f + g
    den = D**2 * f**2 * h
    minima = 100
    area = 0
    counts = 0
    for path, records in data.items():
        # Decode the interleaved binary prefixes directly.
        R = 2 ** len(path)
        lo = [
            sum(((int(j) >> k) & 1) * 2**i for i, j in enumerate(path[::-1]))
            for k in [1, 0]
        ]
        area += Q(1, R * R)
        weights = [Q(0)] * 4
        a = b = c = d = e = Q(0)
        total = 0
        for i, m, t, weight in records:
            weight = Q(weight, 10**9)
            m, t = Q(m), Q(t)
            weights[i] += weight
            total += (
                float(weight)
                * 4
                * pi
                * (13 + (-1 if i % 2 == 0 else 1) * sqrt(19))
                / 30
                * mean(i, m, t)
            )
            if i == 0:
                a += weight / m
                d += weight / t
            elif i == 1:
                b += weight / m
                e += weight / t
            elif i == 2:
                d += weight / m
            elif i == 3:
                c += weight * (1 + t) / m
                e += weight * (t + 1) / (m * t)
        minima = min(minima, total)
        for j in range(2):
            for k in range(2):
                B = 0
                for p, i in [(lo[0] + j, 0), (lo[1] + k, 2)]:
                    if p == 0:
                        assert weights[i + 1] == 0
                    elif p == R:
                        assert weights[i] == 0
                    else:
                        B += weights[i] * p / (R - p) + weights[i + 1] * (R - p) / p
                assert B < Q(3, 2)
        assert (9 - 8 * d) > 0 and (9 - 8 * d) * (9 - 8 * e) > 9

        # Test on both coordinate axes and their sum by expanding squares.
        def quadratic(s, t):
            pair = s + t
            cost = den * Q(9 * (s * s + t * t) - 6 * s * t, 8)
            numerator = ((D * s - pair) ** 2 + Poly(v * pair * pair, v)) * a + (
                (D * t - pair) ** 2 + Poly(v * Q("4.03558205") * pair * pair, v)
            ) * b
            residual = (g * h * s * s - 2 * f * h * s * t + f**2 * t * t) * D**2
            return cost - Poly(numerator, v) * f**2 * h - residual * c

        P = quadratic(1, 0)
        S = quadratic(0, 1)
        J = quadratic(1, 1) - P - S
        for A in [P, 4 * P * S - J**2]:
            assert A.eval(0) > 0 and A.LC() > 0
            assert A.count_roots(0, oo) == 0
            counts += 1
        assert (
            P.degree() == den.degree()
            and S.degree() == den.degree()
            and (4 * P * S - J**2).degree() == 2 * den.degree()
        )
    assert area == 1 and minima > 4.76
    print(
        "Positive-axis root counts:",
        counts,
        "all zero; minimum numerical spherical sum:",
        round(float(minima), 8),
    )


def determinant():
    rng = np.random.default_rng(234)
    n = 2048

    def crand():
        return rng.normal(size=n) + 1j * rng.normal(size=n)

    u, v, H = crand(), crand(), crand()
    k = rng.normal(size=n)
    e, o = abs(crand()), abs(crand())
    N, m, t = np.exp(rng.normal(size=(3, n)))

    def W(z):
        return e * z.real + 1j * o * z.imag

    du = H * u + k * u.conj() + W(v) / N
    dv = -(H * v.conj() + k * v + W(u).conj() / N)
    S = abs(u) ** 2 + abs(v) ** 2
    actual = (du * v.conj() - u * dv) / S
    x = 2 * (u * v).real / S
    y = 2 * (u * v).imag / S
    z = (abs(u) ** 2 - abs(v) ** 2) / S
    expected = (
        2 * H * u * v.conj() / S
        + k * x
        + ((e + o) + (e - o) * (u * u + v.conj() ** 2) / S) / (2 * N)
    )
    assert abs(actual - expected).max() < 1.0e-12
    bound = (1 + m + t) * x * x + (0.5 + m) * y * y + z * z
    assert (
        abs(actual) ** 2
        <= bound * (abs(H) ** 2 / m + k * k / t + (e * e + o * o) / N**2) + 1.0e-12
    ).all()
    assert np.count_nonzero(abs(actual - (expected - 2 * k * x)) > 1e-8) > 2000
    U = np.array([[1, 1], [-1, 1], [0, -2]]) / np.sqrt([2, 6])
    fields = rng.normal(size=(2, n, 3))
    T = np.einsum("ij,pni,ik->pnjk", U, fields, U)
    P, R = T[:, :, :, 0], T[:, :, 1, 1]
    diag = np.stack([P[:, :, 0], R], axis=2)
    h = diag.mean(axis=0)
    g = (diag[0] - diag[1]) / 2
    loss = 1.5 * np.sum(P[:, :, 1] ** 2, axis=0)
    for a, b in [h.T, g.T]:
        loss += 1.125 * (a * a + b * b) - 0.75 * a * b
    assert abs(loss - (fields**2).sum(axis=(0, 2)) / 4).max() < 1.0e-12
    print(
        "Complex determinant and site action:",
        n,
        "cases; reversed conjugate sign detected",
    )


if __name__ == "__main__":
    alternative_check()
    determinant()
