"""Check the complex roots via affine flux transfer, Neumann far boundary."""

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import root
from feedback import test


def transfer(grid, c, eps, r, pmin, B, eta):
    # Use only the background from feedback.py. Solve (30), not the original
    # two initial-value problems. Change variables to integrate on each side.
    # m = (log rho)' .  source = (X')^2. Evaluate powers before casting.
    panels = []
    for y, h, P in grid:
        b = [-2 * p for p in P]
        b[0] -= eps * y
        b[1] -= eps
        a = [-(i + 1) * p / c for i, p in enumerate(P[1:])]
        a[0] += 1
        panels.append(
            (float(y), float(y + h), np.array(b[:48], float), np.array(a[:48], float))
        )
    r = float(r)
    delta = float(eps) * r
    eps, pmin, B, eta = map(float, (eps, pmin, B, eta))
    k = int(round(np.sqrt(-np.log(eps) / 2)))
    ends = np.array([p[1] for p in panels])
    end = min(ends[-1], r + 6.5)

    def fields(y):
        left, _, a, b = panels[min(len(panels) - 1, np.searchsorted(ends, y))]
        x = y - left
        return np.polynomial.polynomial.polyval(x, a), np.polynomial.polynomial.polyval(
            x, b
        )

    # transport v' = H v + J, scaled by rho/delta to resolve small fluxes
    # J' = -(m+H)J - p^2, (rho J)'= -H rho J - rho p^2.
    def density(y, b):
        return fields(y)[0:1]

    rho = solve_ivp(
        density,
        (r, 0),
        [0.0],
        method="DOP853",
        rtol=1.0e-13,
        atol=1.0e-14,
        dense_output=True,
        max_step=0.08,
    ).sol
    rho2 = solve_ivp(
        density,
        (r, end),
        [0.0],
        method="DOP853",
        rtol=1.0e-13,
        atol=1.0e-14,
        dense_output=True,
        max_step=0.08,
    ).sol

    def char(v):
        tau = complex(*v)
        z = tau - 1

        def flow(y, t):
            h, j = t
            m, p = fields(y)
            weight = np.exp((rho(y) if y <= r else rho2(y))[0])
            return [z - m * h - h * h, -h * j - weight * p**2 / delta]

        def propagate(y0):
            a = solve_ivp(
                flow,
                (y0, r),
                np.zeros(2, complex),
                method="DOP853",
                rtol=1e-11,
                atol=1e-13,
                max_step=0.14,
            )
            assert a.success
            return a.y[:, -1]

        hl, jl = propagate(0)
        hr, jr = propagate(end)
        value = (jr - jl) / (hl - hr)
        derivative = hl * value + jl
        q = tau - 2 * eta / (B * (1 - pmin)) * (
            (tau - eps) * derivative + z * delta * value / pmin - pmin
        )
        return (q.real, q.imag)

    a = root(char, [1.5, 1.5], tol=1e-10)
    assert a.success and max(abs(a.fun)) < 1e-8
    print(
        f"k={k} independent transfer: {a.x[0]:.10f}+{a.x[1]:.10f}i |det|={max(abs(a.fun)):.2g}",
        flush=True,
    )
    return complex(*a.x)


if __name__ == "__main__":
    for k, n, order, bits in [(4, 10, 130, 288), (6, 14, 178, 384)]:
        test(k, n, bits, order, "0.51", transfer)
