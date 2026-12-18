"""Independent finite-interval shooting check of the response including eta."""

from gmpy2 import mpfr as R, get_context, exp
from shoot import poly


def test(k, dist, bits, order, step, pair=None):
    get_context().precision = bits
    unit = exp(-2 * k * k)
    step = R(step)

    def background(z, end, save=False):
        eps = z * unit
        w = R(k * k) - R(".5")
        p = y = R(0)
        grid = []
        peak = None
        while y < end:
            h = min(end - y, step, R("0.27") * (y + R(1) / k))
            W = [w]
            P = [p]
            for i in range(order + 2):
                m = (i + 1) // 2
                conv = 2 * sum((P[j] * P[i - j] for j in range(m)), R(0))
                if i % 2 == 0:
                    conv += P[m] ** 2
                W.append(P[i] / (i + 1))
                P.append(
                    (conv + eps * (y * P[i] + (P[i - 1] if i else 0)) - W[i]) / (i + 1)
                )
            w, p = poly(W, h), poly(P, h)
            if save:
                grid.append((y, h, P))
                if P[0] < 0 <= p:
                    dp = [(i + 1) * c for i, c in enumerate(P[1:])]
                    b = h / 2
                    for _ in range(7):
                        b -= poly(P, b) / poly(dp, b)
                    peak = (len(grid) - 1, b, y + b, poly(dp, b))
            y += h
            assert abs(w) < k * k + 200, (y, w)
        if save:
            return grid, peak
        return p * p - w - R(".5")

    def solve(fun, x, y, tol):
        fx = fun(x)
        for _ in range(12):
            fy = fun(y)
            h = fy * (y - x) / (fy - fx)
            if abs(h) < tol:
                return y - h
            x, fx, y = y, fy, y - h
        raise ArithmeticError("secant")

    # Move boundary successively. End errors in the background must
    # be small even after division by the soft scale twice.
    z = R(0)
    prev = R(k)
    for offset in range(2 * k, dist + 1):
        end = R(2 * k + offset)
        z = solve(lambda c: background(c, end), z + prev, z, unit * R("1e-12"))
        prev = exp(-(R(offset - 1) ** 2) / 2)
    eps = unit * z
    grid, (idx, b, r, wp) = background(z, end, True)
    c = R(".5") - eps
    pmin = 1 - wp / c
    U2 = 1 / pmin - 1
    d = solve(
        lambda v: 2 - v + 2 * v * eps - (v + 2) / (2 - 2 * eps) * (eps * r * U2) ** 2,
        R(1),
        R("1.1"),
        unit,
    )
    eta = 2 - d + 2 * d * eps
    B = d + 2 - eta
    sig = 1 / (2 * d)
    print(
        f"k={k} offset={dist} eps={eps:.10e} R={r:.10f} D={d:.13f} eta={eta:.13f}",
        flush=True,
    )
    if callable(pair):
        return pair(grid, c, eps, r, pmin, B, eta)

    def source(y, P):
        h = [p / c for p in P]
        X = [-t for t in h]
        X[0] += y
        X[1] += 1
        return [
            sig * sum(X[i] * h[j - i] for i in range(j + 1)) - (j + 1) * X[j + 1] / B
            for j in range(order)
        ]

    data = [(y, h, P, source(y, P)) for y, h, P in grid]

    def trial(lam, jump):
        a = R(0) if jump else R(1)
        b1 = R(0)
        for n, (y, h, P, S) in enumerate(data):
            v = [a]
            dp = [b1]
            for j in range(order):
                conv = 2 * sum((P[i] * dp[j - i] for i in range(j + 1)), R(0))
                v.append(dp[j] / (j + 1))
                dp.append(
                    (
                        conv
                        + eps * (y * dp[j] + (dp[j - 1] if j else 0))
                        - lam * v[j]
                        + jump * S[j]
                    )
                    / (j + 1)
                )
            a, b1 = poly(v, h), poly(dp, h)
            if n == idx:
                # Differentiate -p^2 v'' in the field coordinate, using
                # X' = p. Include the derivative of the root of u'=0.
                V1 = poly(dp, b)
                V2 = poly([i * t for i, t in enumerate(dp) if i], b)
                V3 = poly([i * (i - 1) * t for i, t in enumerate(dp) if i > 1], b)
                X2 = -poly([i * (i - 1) * t for i, t in enumerate(P) if i > 1], b) / c
                X3 = (
                    -poly(
                        [i * (i - 1) * (i - 2) * t for i, t in enumerate(P) if i > 2], b
                    )
                    / c
                )
                p1 = X2 / pmin
                p2 = (X3 - p1 * X2) / pmin**2
                var = (-V3 + V2 * p1) / pmin + p2 * V1
                move = -V1 / (pmin * U2)
                closure = var + p2 * move - jump * p1 / (2 * eta)
        p = poly(P, h)
        pnext = poly([i * t for i, t in enumerate(P) if i], h)
        return p * b1 - pnext * a, closure

    def det(z):
        lam = 1 - z * eps * r
        f, a = trial(lam, R(0))
        g, b2 = trial(lam, R(1))
        return f * b2 - g * a

    if pair is not None:
        import gmpy2 as mp

        def characteristic(tau):
            a1, b1 = trial(1 - tau, R(0))
            a2, b2 = trial(1 - tau, R(1))
            return (b2 - a2 * b1 / a1) * 2 * eta * tau / (eps * r * U2)

        root = solve(characteristic, mp.mpc(pair), mp.mpc(pair) + R("0.1"), R("1e-10"))
        print(f"k={k} pair={root.real:.10f}+{root.imag:.10f}i", flush=True)
        return root
    val = solve(det, R(0), R(2), R("1e-10"))
    print(
        f"k={k} offset={dist} bits={bits} degree={order} thermal/(eps R)={val:.10f}",
        flush=True,
    )
    return val


if __name__ == "__main__":
    test(4, 10, 300, 150, "0.57")
