"""Finite-window numerical diagnostic; not an enclosure or an input to the proof."""

import gmpy2 as g
from gmpy2 import mpfr as R, exp, log


def poly(p, h):
    r = R(0)
    for z in reversed(p):
        r = r * h + z
    return r


def shoot(k, dist, bits, order, step):
    g.get_context().precision = bits
    end = R(2 * k + dist)

    def integrate(eps, ratio=None):
        y = R(0)
        w = R(k * k) - R("0.5")
        p = R(0)
        a, b = R(1), R(0)
        lam = 1 - eps * ratio if ratio is not None else None
        steps = 0
        flips = 0
        while y < end:
            h = min(end - y, R(step), R("0.31") * (y + R(1) / k))
            W = [w]
            P = [p]
            V = [a]
            D = [b]
            for j in range(order):
                m = (j + 1) // 2
                conv = 2 * sum((P[i] * P[j - i] for i in range(m)), R(0))
                if j % 2 == 0:
                    conv += P[m] * P[m]
                W.append(P[j] / (j + 1))
                P.append(
                    (conv + eps * (y * P[j] + (P[j - 1] if j else 0)) - W[j]) / (j + 1)
                )
                if lam is not None:
                    conv = 2 * sum((P[i] * D[j - i] for i in range(j + 1)), R(0))
                    V.append(D[j] / (j + 1))
                    D.append(
                        (conv + eps * (y * D[j] + (D[j - 1] if j else 0)) - lam * V[j])
                        / (j + 1)
                    )
            w, p = poly(W, h), poly(P, h)
            if lam is not None:
                last = a
                a, b = poly(V, h), poly(D, h)
                flips += int(a * last < 0)
            y += h
            steps += 1
            assert abs(w) < k * k + 100
        assert p > 0
        if lam is None:
            return (p * p - w - R("0.5")) / exp(-2 * k * k)
        assert flips == 1, flips
        return (p * b - (p * p + eps * y * p - w) * a) / eps

    def secant(fun, x, y):
        fx = fun(x)
        for _ in range(7):
            fy = fun(y)
            delta = fy * (y - x) / (fy - fx)
            if abs(delta) < R("2e-13"):
                return y - delta
            x, fx, y = y, fy, y - delta
        raise ArithmeticError("secant")

    scale = exp(-2 * k * k)
    eps = scale * secant(lambda c: integrate(c * scale), R(0), R(k))
    tau = secant(lambda r: integrate(eps, r), R(0), R(8 * k * k))
    L = -log(eps)
    C = tau - 2 * L - log(L)
    print(
        f"k={k} window=2k+{dist} bits={bits} order={order} step={step} eps={eps:.10e} tau/eps={tau:.11f} C={C:.10f}",
        flush=True,
    )
    return eps, tau, C


if __name__ == "__main__":
    shoot(4, 7, 224, 112, "0.48")
