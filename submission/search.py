"""Generate candidate dual coefficients. No verification relies on the optimizer."""

import numpy as np
from scipy.optimize import linprog, OptimizeWarning
import warnings
import json
from pathlib import Path

warnings.filterwarnings(
    "ignore", category=OptimizeWarning, message="Unrecognized options"
)
areas = 4 * np.pi * (13 + np.array([-1.0, 1.0]) * np.sqrt(19)) / 30
z, w = np.polynomial.legendre.leggauss(48)
rad = 1 - ((z + 1) / 2) ** 2


def lines():
    for m in [
        0.08,
        0.16,
        0.22,
        0.26,
        0.28,
        0.30,
        0.32,
        0.36,
        0.44,
        0.55,
        0.7,
        0.9,
        1.1,
        1.2,
        1.32,
        1.45,
        1.6,
        1.9,
        2.25,
        2.8,
        3.5,
        5,
        8,
    ]:
        for t in [1, 1.5, 1.75, 2.0, 2.3, 2.7, 3.5]:
            n = round(t * m, 5)
            L = np.dot(w, 1 / np.sqrt((1 + (m + n) * rad) * (1 + (m - 0.5) * rad))) / 2
            for i in [0, 1]:
                h = [0.0] * 6
                h[i] = 1 / m
                h[i + 3] = 1 / n
                yield i, areas[i] * L, h, (i, m, n)
    for m in [
        0.1,
        0.25,
        0.4,
        0.55,
        0.7,
        0.82,
        0.93,
        1.03,
        1.12,
        1.22,
        1.35,
        1.48,
        1.65,
        1.9,
        2.25,
        3.0,
        4.5,
        7.0,
        12,
        24,
        55,
    ]:
        L = np.dot(w, 1 / (1 + m * rad)) / 2
        yield 2, L * areas[0], [0, 0, 0, 1 / m, 0, 0], (2, m, 0)
        for b in [0.35, 0.5, 0.65, 0.75, 0.85, 0.93, 1.0, 1.1, 1.3, 1.6, 2, 3]:
            yield 3, L * areas[1], [0, 0, (1 + b) / m, 0, (1 + 1 / b) / m, 0], (3, m, b)


pool = list(lines())
kind, inter, slope, _ = zip(*pool)
kind = np.array(kind)
idx = np.eye(4)[kind].T
slope = np.array(slope).T
inter = np.array(inter)
base = np.array([1.125, 1.125, -0.375] * 2)


def prep(B):
    global spectra, stack
    spectra = []
    for x in np.linspace(0, 1, 81):
        r = x + (1 - x) * 4.03558205
        t, u = B(r)
        B2 = np.array([t * t, u * u, t * u])
        h1 = np.array([1 - 2 * t * x, 0, -u * x]) + x * B2
        h2 = np.array([0, 1 - 2 * u * x, -t * x]) + x * r * B2
        spectra.append(
            np.column_stack([h1, h2, [x * r, x / r + 1e-8, -x], np.zeros((3, 3))])
        )
    spectra.append(np.eye(6)[3:])
    stack = np.stack(spectra)


def cover(a, b, c, d, cut=4.766):
    rows = []
    limits = [(0, None)] * len(pool)
    for i, v in enumerate([b == 1, a == 0, d == 1, c == 0]):
        if v:
            for j in np.flatnonzero(kind == i):
                limits[j] = (0, 0)
    for p in (a, b):
        for q in (c, d):

            def f(x):
                return [x / (1 - x), (1 - x) / x] if 0 < x < 1 else [0, 0]

            rows.append(np.array(f(p) + f(q)) @ idx)
    bounds = [1.5] * 4

    def add(v, q):
        rows.append(v @ slope)
        bounds.append(q)

    for x, y in [(1, 0), (0, 1), (1, 1), (1, 0.6), (1, 0.8)]:
        for mat in spectra[::16] + [spectra[-1]]:
            z = np.array([x * x, y * y, 2 * x * y])
            add(z @ mat, z @ base[:3])
    for j in range(41):
        res = linprog(
            -inter,
            np.array(rows),
            np.array(bounds),
            bounds=limits,
            options={"threads": 1},
        )
        if -res.fun < cut:
            return -res.fun, None
        M = base[:3] - stack @ (slope @ res.x)
        v, w, t = M.T
        ev = (v + w) / 2 - np.hypot((v - w) / 2, t)
        err = min(0, ev.min())
        for ids in (np.arange(len(ev) - 1), [len(ev) - 1]):
            i = ids[np.argmin(ev[ids])]
            u, v, w = M[i]
            if ev[i] < -1e-6:
                x, y = np.linalg.eigh([[u, w], [w, v]])[1][:, 0]
                z = np.array([x * x, y * y, 2 * x * y])
                add(z @ spectra[i], z @ base[:3])
        scale = 1 + (-err + 1e-6) / 0.75
        if -res.fun / scale > cut:
            return -res.fun / scale, res.x / scale
    return -res.fun, None


def tree():
    out = {}

    def visit(a, b, c, d, k, path):
        _, T = cover(a, b, c, d)
        if T is not None:
            out[path] = [
                [*pool[j][-1], int(T[j] * 0.9992 * 10**9)]
                for j in np.flatnonzero(T)
                if T[j] > 2e-9
            ]
            return
        if k >= 9:
            raise ArithmeticError((a, b, c, d, path))
        for i in range(2):
            for j in range(2):
                left = a + i * (b - a) / 2
                s = c + j * (d - c) / 2
                visit(
                    left,
                    left + (b - a) / 2,
                    s,
                    s + (d - c) / 2,
                    k + 1,
                    path + str(2 * i + j),
                )

    visit(0, 1, 0, 1, 0, "")
    return out


if __name__ == "__main__":
    prep(lambda r: (1 / (1 + r), 1 / (1 + r)))
    out = tree()
    print("Candidate leaves:", len(out), "maximum depth:", max(map(len, out)))
    Path(__file__).with_name("candidate.json").write_text(
        json.dumps(out, indent=1) + "\n"
    )
