"""Independent radial flux integration in log |d log r|. Numerical only."""

from math import exp, expm1, log, sqrt, pi
from scipy.integrate import solve_ivp
from numpy.polynomial.legendre import leggauss


def raw(d, u, tol=4e-11):
    p = d * (d - 1) / 2
    k = u * sqrt(p)
    nh = (d - 2) * k**4 / (2 * (d - 1) * (k * k + p) ** 2)
    tc = log((d - 2) / (2 * (d - 1)))
    rc = exp(tc / d)
    velocity = rc ** (d - 1) * sqrt(expm1(-tc))

    def mat(t):
        f = -expm1(-t)
        q = exp((2 / d - 1) * t)
        la = k * k + p * q
        a = exp((1 - 4 / d) * t) * (la / (k * k + p)) ** 2
        return t * a / f, t * exp(-2 * t / d) * (k / d) ** 2 * (
            1 - d * (d - 2) * q / la
        ) / a

    def outside(logabs, y):
        t = exp(logabs)
        m, n = mat(t)
        q = (1 - 4 / d) * t
        return [m * exp(-q) * y[1], n * exp(q) * y[0] + q * y[1]]

    def inside(logabs, y):
        m, n = mat(-exp(logabs))
        return [m * y[1], n * y[0], m * y[3], n * y[2]]

    def solve(fn, span, y):
        ans = solve_ivp(fn, span, y, method="DOP853", rtol=tol, atol=tol * 1e-4)
        if not ans.success:
            raise RuntimeError(ans.message)
        return ans.y[:, -1]

    lo = -35 - log(1 + u * u)
    z, j, last = 1.0, 0.0, log(92)
    for stop in [log(v) for v in range(80, 0, -12)] + [lo]:
        z, j = solve(outside, (last, stop), [z, j])
        size = max(abs(z), abs(j))
        z, j, last = z / size, j / size, stop
    j *= exp(-(1 - 4 / d) * exp(lo))
    a, b, g, h = solve(inside, (lo, log(-tc)), [-z / j, -1.0, 1.0, 0.0])
    f = -expm1(-tc)
    la = k * k + p * rc ** (2 - d)
    ac = d * (d - 2) * k * k * rc ** (4 - 2 * d) / (4 * la**2)
    bc = (
        d
        * (d - 2)
        * rc ** (5 - 2 * d)
        / (4 * la**2)
        * (la / (d - 1) + (d - 1) * rc**2 * f)
    )
    dr = mat(tc)[0] * d / (tc * rc)
    phi = ac * a + bc * dr * b
    psi = ac * g + bc * dr * h
    T = d / (4 * pi)
    return 4 * velocity * sqrt(p) / nh * (2 * T * (phi / d) ** 2 + psi**2 / (8 * T))


if __name__ == "__main__":
    for d in [45, 46, 10, 4]:
        p, w = leggauss(18)
        t = log((d - 2) / (2 * (d - 1)))
        sound = exp(t * (1 - 1 / d)) * sqrt(expm1(-t)) * (d - 1) ** 1.5
        r = 0.0
        lo = 0.0
        for hi in [0.12, 0.25, 0.5, 1, 2, 4, 8, 16, 32]:
            inc = (
                sum(v * raw(d, lo + (hi - lo) * (0.5 * x + 0.5)) for v, x in zip(w, p))
                * (hi - lo)
                / 2
            )
            r += inc
            if hi >= 8:
                print(
                    "d",
                    d,
                    "cut",
                    hi,
                    "raw",
                    r,
                    "extrapolation",
                    r + inc / 3,
                    "gap",
                    r + inc / 3 - sound,
                    flush=True,
                )
            lo = hi
