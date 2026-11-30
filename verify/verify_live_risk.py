"""Run from the repository root with MoonBit, Node.js, NumPy and SciPy."""
import csv
import subprocess
from statistics import NormalDist

import numpy as np

from verify_socp_misocp import reference_production


for percent in (1, 5, 10):
    output = subprocess.check_output(
        ["moon", "run", "src/risk_demo", "--target", "js", "--", str(percent)],
        text=True,
    )
    row, = csv.DictReader(output.splitlines())
    assert int(row["risk_percent"]) == percent
    ref = reference_production(NormalDist().inv_cdf(1 - percent / 100))
    x = [float(row[f"x{i}"]) for i in (1, 2, 3)]
    np.testing.assert_allclose(x, ref.x, atol=1e-3, rtol=0)
    diff = abs(float(row["profit"]) + ref.fun)
    assert diff < 1e-5 and abs(float(row["capacity_residual"])) < 1e-6
    print(f"{percent}%: live objective difference {diff:.3g}")
