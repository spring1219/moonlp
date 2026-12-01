"""Run and validate the machine-readable MoonBit examples."""
import json
import math
import subprocess
from pathlib import Path

import numpy as np


FEASIBILITY_TOL = 1e-6


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def parse_case_output(output):
    require(len(output.splitlines()) == 1, "Expected one line of JSON on stdout")
    result = json.loads(output)
    require(isinstance(result, dict), "Expected a JSON object on stdout")
    return result


def run_example_case(name):
    output = subprocess.check_output(
        ["moon", "run", "src/examples", "--target", "js", "--", "--case", name],
        cwd=Path(__file__).resolve().parents[1],
        text=True,
    )
    return parse_case_output(output)


def is_finite_number(value):
    return type(value) in (int, float) and math.isfinite(value)


def finite_vector(result, field, size):
    values = result.get(field)
    require(
        isinstance(values, list) and len(values) == size and all(map(is_finite_number, values)),
        f"Expected {size} finite numbers for {field}",
    )
    return np.array(values, dtype=float)


def binary_vector(result, field, size):
    values = finite_vector(result, field, size)
    require(
        np.all(np.minimum(np.abs(values), np.abs(values - 1)) <= FEASIBILITY_TOL),
        f"{field} must contain binary decisions",
    )
    return np.rint(values)


def portfolio_weights(result, with_selection=False):
    weights = finite_vector(result, "weights", 6)
    tol = FEASIBILITY_TOL
    require(np.all(weights >= -tol) and np.all(weights <= 0.5 + tol), "Weight bounds")
    require(abs(weights.sum() - 1.0) <= tol, "Portfolio budget")
    if with_selection:
        selected = binary_vector(result, "selected", 6)
        require(selected.sum() <= 3, "Portfolio cardinality")
        require(
            np.all(weights >= 0.1 * selected - tol) and np.all(weights <= 0.5 * selected + tol),
            "Weight and selection linkage",
        )
    return weights


def compare_objective(result, computed, optimum, tolerance):
    require(result.get("status") == "Optimal", "Expected Optimal solver status")
    reported = result.get("objective")
    require(is_finite_number(reported), "Expected a finite objective")
    np.testing.assert_allclose(reported, computed, atol=tolerance, rtol=0, err_msg="Recomputed objective")
    np.testing.assert_allclose(reported, optimum, atol=tolerance, rtol=0, err_msg="Independent optimum")
    return computed, optimum


def verify_live_case(name, validate, vector_field, infeasible, suboptimal, binary_field=None):
    result = run_example_case(name)
    computed, optimum = validate(result)
    values = result[vector_field]
    for changes in (
        {"status": "NumericalError"},
        {"objective": result["objective"] + 1.0},
        {"objective": math.inf},
        {vector_field: values[:-1]},
        {vector_field: [True, *values[1:]]},
        {vector_field: [math.nan, *values[1:]]},
        {vector_field: infeasible},
    ):
        with np.testing.assert_raises(AssertionError):
            validate({**result, **changes})
    if binary_field is not None:
        bits = result[binary_field]
        with np.testing.assert_raises_regex(AssertionError, "must contain binary decisions"):
            validate({**result, binary_field: [0.5, *bits[1:]]})
        for invalid in (bits[:-1], [True, *bits[1:]], [math.nan, *bits[1:]]):
            with np.testing.assert_raises(AssertionError):
                validate({**result, binary_field: invalid})
    with np.testing.assert_raises_regex(AssertionError, "Independent optimum"):
        validate({"status": "Optimal", **suboptimal})
    reported = result["objective"]
    print(
        f"[PASS] Live {name}: MoonBit={reported:.12g}, recomputed={computed:.12g}, "
        f"reference={optimum:.12g}, |diff|={abs(reported - optimum):.2e}"
    )
