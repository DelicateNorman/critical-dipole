"""Independent diagnostics on the saved angles. Does not call designs.py."""

import json
from pathlib import Path
import numpy as np
import mpmath as mp


def evaluate(v):
    M, N = v["M"], v["N"]
    c = v["c"]
    z = list(map(mp.mpf, v["z"]))
    q = len(c)
    pts = []
    for j, h in enumerate(c):
        if h % 2:
            pts.append((z[j], 1))
        if h > 1:
            for sign in (-1, 1):
                pts.append((z[j] + sign * z[q + j - 1], h // 2))
    assert 2 * sum(w for a, w in pts) == N
    # Recursively evaluate Chebyshev polynomials in cos(theta).
    out = [mp.mpf(0)] * (M + 6)
    for a, w in pts:
        b = mp.cos(a)
        prev, cur = mp.mpf(1), b
        for k in range(1, len(out)):
            out[k] += 2 * w * cur
            prev, cur = cur, 2 * b * cur - prev
    out[1] += mp.mpf(N) / 2
    err = max(abs(a) for a in out[1 : M - 1]) / N
    assert err < mp.mpf("1e-57")
    assert abs(out[M - 1]) > mp.mpf("1e-4") * N
    print(M, mp.nstr(err, 4), mp.nstr(out[M - 1] / N, 10))
    return pts


def field(v, pts):
    # Check vector Biot-Savart values around the aperture against the all-mode kernel.
    radius = 0.76
    charges = np.array([(float(a) * s, h / v["N"]) for a, h in pts for s in (-1, 1)])
    z = np.exp(1j * charges[:, 0])
    weights = charges[:, 1]
    p = radius * np.exp(2j * np.pi * np.arange(2048) / 2048)
    direct = np.mean(np.abs((1 / (p[:, None] - z)) @ weights - 0.5) ** 2)
    r = z[:, None] / z
    via_kernel = (
        (weights @ (r / (1 - radius**2 * r)) @ weights).real
        + np.dot(weights, z.real)
        + 0.25
    )
    assert abs(direct - via_kernel) < 1.0e-13
    print("direct vs kernel", v["M"], direct, via_kernel)


def alias(M):
    # Test the low-pass interpolation and the two-frequency inversion with independent real sources.
    b = M // 5
    u = np.arange(M)
    j = (u + M // 2) % M - M // 2
    rng = np.random.default_rng(1904 + M)
    residual = rng.normal(size=(4, M))
    Y = np.fft.ifft(residual)

    def F(t):
        z = 2j * np.pi * t
        sign = (np.exp(z) - 1) / np.where(t == 0, 1, z)
        return (
            np.where(t == 0, 1, sign) * Y[0]
            - z**2 * Y[1] / 6
            - z**3 * Y[2] / 24
            - z**4 * Y[3] / 120
        )

    t = u / M
    # Transition inside the single-copy portions (smoothness not needed for this numerical identity).
    fade = np.clip((np.minimum(u, M - u) - b / 2) / (b / 2), 0, 1)
    S = fade * (F(t) - F(t - 1)) / (1j * np.pi)
    D = np.where(
        t <= 0.5, F(t) - 1j * np.pi * t * S, F(t - 1) - 1j * np.pi * (t - 1) * S
    )
    d, s = np.fft.fft(D).real, np.fft.fft(S).real
    # Fit value and half-derivative on -1,0,1 using a real trigonometric basis.
    freqs = 2 * np.pi * np.arange(1, 5) / M
    T = np.outer(j, freqs)
    U = np.c_[np.cos(T), np.sin(T)]
    V = np.c_[-0.5 * freqs * np.sin(T), 0.5 * freqs * np.cos(T)]
    ids = [M - 1, 0, 1]
    h = np.linalg.lstsq(np.r_[U[ids], V[ids]], np.r_[s[ids], d[ids]], rcond=None)[0]
    s -= U @ h
    d -= V @ h
    assert max(abs(np.r_[s[ids], d[ids]])) < 1.0e-7
    y = 2j * np.pi * np.arange(1, M - b + 1)[:, None] / M
    P = np.exp(y * j)
    a, c, e, f = residual
    g = (
        a
        - np.roll(a, 1)
        + d * y
        + s * y**2 / 2
        + c * y**3 / 6
        + e * y**4 / 24
        + f * y**5 / 120
    )
    err = np.max(abs((P * g).sum(1))) / (
        M + np.linalg.norm(s, 1) + np.linalg.norm(d, 1)
    )
    print("alias residual", M, err)
    assert err < 1e-10


if __name__ == "__main__":
    mp.mp.dps = 90
    for row in json.loads(Path(__file__).with_name("angles.json").read_text()):
        p = evaluate(row)
        if row["M"] in (9, 25, 49):
            field(row, p)
    for M in (35, 48, 75, 102):
        alias(M)
