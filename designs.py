"""Finite equal-current designs. SciPy proposes centers; Arb certifies exact zeros."""

from flint import arb as R, arb_mat as RM, ctx
import numpy as np
from pathlib import Path
import json
import sys
from scipy.optimize import root


def trial(M, N):
    a = np.arange(1, (M + 1) // 2)
    w = (1 - np.cos(2 * np.pi * a / M)) * N / M
    c = np.diff(np.r_[0, np.rint(w.cumsum())]).astype(int)
    if c[0] != 1 or min(c[1:]) < 2 or 2 * sum(c) != N:
        return None
    q = len(a)
    k = (2 * np.pi / M) * np.arange(1, M - 1)[:, None]
    b = c - c % 2

    def fun(z):
        x = a + z[:q]
        v = np.r_[0, z[q:]]
        co = np.cos(k * x)
        si = np.sin(k * x)
        d = np.sqrt(np.abs(v)) * k
        y = np.where(v >= 0, np.cos(d), np.cosh(d))
        ds = np.where(v >= 0, np.sinc(d / np.pi), np.sinh(d) / np.maximum(d, 1.0e-20))
        ds = np.where(v == 0, 1, ds)
        t = c + b * (y - 1)
        g = (co * t).sum(1)
        g[0] += N / 4
        return g / k[:, 0], np.c_[-si * t, (-k * 0.5 * co * b * ds)[:, 1:]]

    res = root(fun, np.zeros(M - 2), jac=True, tol=1.0e-10)
    if np.max(abs(res.fun)) > 1.0e-8:
        return None
    return res.x[q:].min(), res.x[q:].max(), res.x, c


cases = [
    (9, 42),
    (13, 118),
    (17, 266),
    (25, 818),
    (33, 1872),
    (49, 6078),
    (65, 14056),
    (97, 46698),
    (129, 109364),
    (193, 365364),
    (257, 862324),
]


def evaluate(z, mult, N):
    # Variables are angles, then half-widths, all in radians.
    n = len(z)
    q = len(mult)
    F = RM(n, 1)
    A = RM(n, n)
    for k in range(1, n + 1):
        f = R(N) / 4 if k == 1 else R(0)
        for j, w in enumerate(mult):
            b = w - w % 2
            s, c = (z[j] * k).sin_cos()
            if j:
                sr, cr = (z[j + q - 1] * k).sin_cos()
                g = w % 2 + b * cr
                A[k - 1, j + q - 1] = -c * b * sr * k
            else:
                g = R(w)
            f += c * g
            A[k - 1, j] = -s * g * k
        F[k - 1, 0] = f
    return F, A


def propose(M, N):
    v = trial(M, N)
    assert v is not None and v[0] > 0
    c = list(map(int, v[3]))
    q = len(c)
    assert len(c) * 2 == M - 1 and c[0] == 1 and min(c[1:]) >= 2 and 2 * sum(c) == N
    r = v[2]
    z = [
        R(float(x))
        for x in np.r_[np.arange(1, q + 1) + r[:q], np.sqrt(r[q:])] * (2 * np.pi / M)
    ]
    for _ in range(3):
        f, A = evaluate(z, c, N)
        d = A.solve(f)
        z = [(x - d[i, 0]).mid() for i, x in enumerate(z)]
    return dict(M=M, N=N, c=c, z=[x.str(67, radius=False) for x in z])


def certificate(data):
    M, N, c = data["M"], data["N"], data["c"]
    n = M - 2
    z = [R(x).mid() for x in data["z"]]
    assert (
        len(z) == n
        and len(c) * 2 == M - 1
        and c[0] == 1
        and min(c[1:]) >= 2
        and 2 * sum(c) == N
    )
    assert all(type(v) is int for v in c)
    assert type(M) is int and type(N) is int and M >= 5
    rad = R(2) ** -125
    box = [R(x, rad) for x in z]
    assert all(0 < x < R.pi() for x in box)
    f, J = evaluate(z, c, N)
    B = J.inv().mid()
    assert abs(B.det()) > 0
    _, A = evaluate(box, c, N)
    D = B * A
    step = B * f
    eta = max(abs(step[i, 0]) for i in range(n))
    rho = max(sum(abs(D[i, j] - int(i == j)) for j in range(n)) for i in range(n))
    assert eta < rad / 4 and rho < R(1) / 4
    threshold = M / (1 - (2 * R.pi() / M).cos())
    assert N > threshold and N < (M + 1) / (1 - (2 * R.pi() / (M + 1)).cos())
    print(
        f"M={M:3} N={N:7} exact through {n:3}, row norm ~ {float(rho):.2g}, counts {c[:5]}",
        flush=True,
    )
    return z, c


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    ctx.prec = 260
    path = Path(__file__).with_name("angles.json")
    if sys.argv[1:] == ["--search"]:
        print(json.dumps([propose(M, N) for M, N in cases], indent=1))
    else:
        data = json.loads(path.read_text())
        assert [(v["M"], v["N"]) for v in data] == cases
        for v in data:
            certificate(v)
        from copy import deepcopy

        for i in range(3):
            wrong = deepcopy(data[2])
            if i == 0:
                wrong["z"][0] = "0.321"
            elif i == 1:
                wrong["c"][1] += 1
                wrong["c"][2] -= 1
            else:
                wrong["N"] -= 1
            try:
                certificate(wrong)
            except AssertionError:
                print("rejected", ["angle", "group sizes", "wire count"][i])
            else:
                raise AssertionError("accepted negative control")
