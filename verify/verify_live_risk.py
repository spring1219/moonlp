"""Run from the repository root with MoonBit, Node.js, NumPy and SciPy."""
import csv
import subprocess
from math import hypot, isfinite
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
    quantile = NormalDist().inv_cdf(1 - percent / 100)
    ref = reference_production(quantile)
    x = np.array([float(row[f"x{i}"]) for i in (1, 2, 3)])
    np.testing.assert_allclose(x, ref.x, atol=1e-3, rtol=0)
    profit = float(x @ [50.0, 65.0, 45.0])
    mean = float(x @ [2.0, 3.0, 1.5])
    sigma = hypot(*(x * [0.5, 0.8, 0.4]))
    residual = mean + quantile * sigma - 100.0
    gap = float(row["duality_gap"])
    np.testing.assert_allclose(float(row["profit"]), profit, atol=1e-8, rtol=0)
    np.testing.assert_allclose(float(row["capacity_residual"]), residual, atol=1e-8, rtol=0)
    assert min(x) >= -1e-8 and sum(x) <= 40 + 1e-6
    assert residual <= 1e-6 and isfinite(gap) and 0 <= gap <= 1e-5
    diff = abs(profit + ref.fun)
    assert diff < 1e-5
    print(f"{percent}%: live objective difference {diff:.3g}")
