from ctypes import CDLL, c_int, c_double, POINTER
import numpy as np
from math import pi, sqrt
from numpy.polynomial.legendre import leggauss

op = CDLL("./static.so").density
op.argtypes = [c_int, c_double, c_double, c_double, POINTER(c_double)]
op.restype = c_double


def evaluate(d, u, rate=16, L=36):
    a = (c_double * 5)()
    den = op(d, u, rate, L, a)
    return den, np.array(a)


def setup(d):
    e = 1 / d
    lam = 1 - 2 * e
    v = (1 + 1 / lam) ** (e - 1) / sqrt(lam)
    return v * (d - 1) ** 1.5, v * lam / pi / sqrt(2 * (1 - e))


def integrate(d, rate=16, order=24, cut=10, L=36, start=0.0):
    sound, f = setup(d)
    nodes, weights = leggauss(order)
    res = np.zeros(2)
    lo = start
    scale = sqrt(2 / d)
    grid = []
    while scale < 1:
        grid.append(scale)
        scale *= 2
    for hi in grid + [1, 2, 4, 8, 16, 32, 64, 128, cut]:
        if hi > cut:
            continue
        if hi <= lo:
            continue
        for x, z in zip(nodes, weights):
            u = (lo + hi + (hi - lo) * x) / 2
            res += z * (hi - lo) * evaluate(d, u, rate, L)[1][3:] / 2
        lo = hi
    return sound, f * res


def estimate(d, rate=32, order=22, cut=16):
    # Leading-tail extrapolation. Evaluate the added panel separately at the same precision.
    t, b = integrate(d, rate, order, cut)
    _, extra = integrate(d, rate, order, 2 * cut, start=cut)
    if not np.all(extra > 0):
        raise ArithmeticError("tail check failed")
    z = b + extra
    r = z + extra / 3
    return t, z.sum(), r.sum(), r[1] / r.sum()


if __name__ == "__main__":
    print("d,sound,raw32,static,gap,scaled,half_share")
    for d in list(range(4, 49)) + [50, 60, 100, 500, 2000, 10000]:
        t, z, r, f = estimate(d, 48 if d < 500 else 128, 26)
        print(d, t, z, r, r - t, d * (r / t - 1), f, sep=",", flush=True)
