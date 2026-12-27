"""Check arithmetic inputs and margins in the Chernoff audit.
The Airy approximation and analytic inequalities are paper inputs.
"""

import re
import subprocess as sp
from fractions import Fraction as F
from math import factorial
from pathlib import Path

if not __debug__:
    raise RuntimeError("Assertions must be enabled")
root = Path(__file__).resolve().parents[1] / "notes/probability"
out = sp.check_output(
    ["node", str(root / "chernoff-certificate.js")], text=True
).strip()
expected = re.search(
    r"\x60{3}text\s*\n(.*?)\n\x60{3}",
    (root / "chernoff-location-audit-appendix.md").read_text(),
    re.S,
)
assert expected and out == expected[1].strip()
print(out)
lines = [[int(v) for v in row.split()] for row in out.splitlines()]
assert len(lines) == 6
large = min(lines[0] + lines[1]) * F(1, 10**14)
small = min(lines[2] + lines[3]) * F(1, 10**6)
et = 57 * 28**4 * F(224, 3) ** 261 / factorial(261)
assert et < F(1, 10**22)
assert 2 * F(1, 10**22) + F(5, 10**21) < F(1, 10**19)
error = 4 * 27 * 104**3 * F(1, 10**19)
assert error < F(13, 10**12) and min(small, large) > 7 * error
v, w = [[F(x, 10**17) for x in row] for row in lines[-2:]]
assert 0 < v[0] < v[1] < F(9, 8) and 0 < w[0] < w[1]
for x in v:
    assert F("3.40518984290343") ** 3 < 32 * x**3 < F("3.40518984290344") ** 3
for x in w:
    assert F("0.54191270787096") ** 6 < x < F("0.54191270787097") ** 6
    assert F("0.39892752541574") ** 4 < x < F("0.39892752541575") ** 4
# Verify rational slack in the last-zero estimate.
b = F(27, 512)
assert 2 * b + b * b / 3 < F(11, 100)
assert F(11, 4) * F(100, 89) < F(16, 5)
assert F(2, 5) / F(16, 5) == F(1, 8)
assert 2 * F(7, 2) + F(3, 2) * 2 == 10 and F(63, 4) < 16 and F(7, 2) < 2**2
assert F(5, 2) / (1 + 10 * b + 16 * b * b) > F(159, 100)
assert 8 * F(1, 8) * (F(159, 100) - F(3, 2)) == F(9, 100)
assert 2 * F(3, 70) ** 2 < F(61, 1000) ** 2
assert F(9, 100) - F(61, 1000) == F(29, 1000)
print("All six rows and the endpoint and tail arithmetic agree.")
