"""Independent symbolic checks of the normalization and matching identities."""

import sympy as s

if not __debug__:
    raise RuntimeError("enable assertions")
e, b, x, w, t = s.symbols("e b x w t", positive=True)
lam = 1 - 2 * e
a = e / (2 * lam)
c = a + s.Rational(1, 2)
g = 1 - w
h = e / 2 + b / 4
z0 = e / 2 - b / 4
ell = x * g / w
z = a - ell / 4
r = w * (g / 2 + z)
R = -(g**2 + 2 * e * w * g) / 4 + r * r / ((1 - x) * w**2)
expanded = ((e / 2 - ell / 4) * g * g + (a - e / 2) * g + e * x * w * g / 2 + z * z) / (1 - x)
assert s.cancel(R - expanded) == 0
assert s.expand(e * b / 2 + z0 * z0 - h * h) == 0


def jet(q):
    return s.simplify(
        s.series(q.subs({b: t * b, e: t * e}), t, 0, 3).removeO().subs(t, 1)
    )


wh = 1 / (1 + b)
F = c * wh - wh**2 / 2
assert jet(F - (1 - wh) / 4 - z0 * b - wh**2 * (h + e * e)) == 0
X = 1 + 1 / lam
d = 1 / e
assert s.cancel(d * X / 2 + (d - 1) * (1 - X)) == 0
assert s.cancel(lam / (1 - e) ** 2 - 1 + e**2 / (1 - e) ** 2) == 0
print("PASS critical bracket, prefactor, boundary residual, horizon constant")
y = s.symbols("y", positive=True)
v = 1 / (1 + y * y) ** 2
A = [s.integrate(v * f, (y, 0, s.oo)) for f in [1, y * y, 1 / (1 + y * y)]]
assert A == [s.pi / 4, s.pi / 4, 3 * s.pi / 16]
assert (
    s.simplify(2 + 2 * s.log(2) * A[1] / A[0] - 4 * A[2] / A[0] - (2 * s.log(2) - 1))
    == 0
)
print("PASS integrals", A, "correction", 2 * s.log(2) - 1)
