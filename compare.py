"""Cross-check the two formulations pointwise, including sensitivity controls."""

from radial import raw
from spectrum import evaluate, setup

worst = 0.0
missing = []
for d in (4, 10, 45, 46):
    norm = setup(d)[1]
    for u in (0.02, 0.15, 0.8, 3.0, 10.0):
        a = raw(d, u)
        val, fields = evaluate(d, u, 64, 42)
        b = norm * val
        err = abs(a - b) / a
        if not 0 <= err < 5e-6:
            raise ValueError((d, u, a, b))
        worst = max(worst, err)
        missing.append(abs(norm * fields[3] - a) / a)
        print("d", d, "u", u, "relative discrepancy", format(err, ".4g"))
if not max(missing) > 0.1:
    raise ValueError("Did not detect loss of half-turn")
print("PASS largest relative discrepancy", worst)
print("Omitting regular square gives worst relative discrepancy", max(missing))
