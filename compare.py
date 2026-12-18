"""Reproduce a sample of the two solvers and the two real scale laws."""
from math import log, sqrt, pi
from feedback import test
from shoot import shoot
from transfer import transfer


def verify(k, window, bits, n, seed):
    root = complex(test(k, window, bits, n, "0.61", seed))
    check = test(k, window, bits + 32, n + 12, "0.51", transfer)
    assert abs(root - check) < 2e-8
    assert abs(root.conjugate() - check) > 1
    assert abs(root - 1 - check) > 0.9
    print(f"agreement {abs(root - check):.3g}; conjugate and shifted controls rejected")
    return root


def even():
    J = sqrt(pi / 2)
    print("frozen target", log(4 / pi) - 1)
    print("feedback limit", 2 * (J - 1 / J) / log(2))
    print("first correction", 1 + (pi - 1) / (2 * log(2)))
    for k, length, bits, order in [(4, 10, 300, 150), (6, 14, 428, 212)]:
        shoot(k, 8, bits, order, "0.45")
        test(k, length, bits, order, "0.58")


if __name__ == "__main__":
    even()
    low = verify(4, 10, 256, 118, "1.6+1.2j")
    high = verify(6, 14, 352, 175, "1.7+1.1j")
    assert low.real < 1.5 < high.real
