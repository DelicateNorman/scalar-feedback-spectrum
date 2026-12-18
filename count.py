"""Comparison strip ONLY: argument principle diagnostic vs modulus/phase counting."""

import numpy as np
from scipy.special import loggamma
from scipy.optimize import brentq
from math import log, pi, sqrt, floor


def log_kernel_ratio(z):
    # branch at t=0 has imaginary part pi
    v = (z - 1) * (log(2) / 2) + loggamma((1 + z) / 2)
    u = (z / 2 - 1) * log(2) + loggamma(z / 2)
    ratio = (z / (z + 1)) * np.exp(u - v) / sqrt(pi / 2)
    return log(2 / (pi - 1)) + v + 1j * pi + np.log(1 - ratio)


def phase(H):
    T = brentq(lambda t: log_kernel_ratio(0.5 + 1j * t).real + H / 2, 0, 2 * H)
    arg = T * H - log_kernel_ratio(0.5 + 1j * T).imag
    return 1 + floor(arg / (2 * pi)), T


def winding(H, N):
    # Recalculate the kernel from the two Gaussian moments separately;
    # multiply by the positive scale exp(-max((1-x)*H,0)).
    p = np.array([0.5, 2, 2 + 2j * H, 0.5 + 2j * H, 0.5])
    z = np.concatenate(
        [
            np.linspace(a, b, N if a.real == b.real else 1024, endpoint=False)
            for a, b in zip(p, p[1:])
        ]
    )
    # On the left side the argument turns sharply when |K exp((1-z)H)/(1+z)|
    # crosses one. Locate that region on a coarse grid, then resolve it.
    left = z[z.real == 0.5]
    m = np.argmin(np.abs(log_kernel_ratio(left).real + H / 2))
    center = left[m].imag
    zoom = np.linspace(center + 2 / H, center - 2 / H, 1024 * H)
    coarse = left.imag
    rows = np.sort(np.r_[coarse[coarse > 0], zoom])[::-1]
    z = np.r_[z[: 1024 + N + 1024], 0.5 + 1j * rows]
    a = (1 - z) * H
    # apply common positive scaling to both terms
    f = (1 + z) * np.exp(-np.maximum(0, a.real)) - 2 / (pi - 1) * np.exp(
        a - np.maximum(0, a.real)
    ) * (
        -(1 + z) * np.exp((z - 1) * log(2) / 2 + loggamma((1 + z) / 2))
        + z / sqrt(pi / 2) * np.exp((z / 2 - 1) * log(2) + loggamma(z / 2))
    )
    angles = np.angle(np.roll(f, -1) / f)
    return round(np.sum(angles) / (2 * pi)), max(abs(angles))


if __name__ == "__main__":
    target = (0.5 + 2 * log(2 * sqrt(pi) / (pi - 1))) / pi**2
    print("linear coefficient prediction", target)
    for H in (16, 32, 64, 128, 256, 512):
        n, T = phase(H)
        n2, jump = winding(H, 10 * H * H)
        assert n == n2, (n, n2)
        print(
            f"H={H} T={T:.7f} N={n} winding={n2} max_angle_step={jump:.4f} linear={(n - H**2 / pi**2) / H:.8f}"
        )

    for H in (1024, 8192, 65536, 524288, 4194304):
        n, T = phase(H)
        print(f"phase only H={H} linear={(n - H**2 / pi**2) / H:.8f}")

    # This compares large-H phase counting to the subleading coefficient.
    # The first draft doubled the T/2 contribution; that value must fail.
    estimate = (n - H**2 / pi**2) / H
    assert abs(estimate - target) < 0.001
    assert abs(estimate - (target + 0.5 / pi**2)) > 0.04
    print("doubled phase contribution rejected")
