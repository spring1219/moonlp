"""
Independent mathematical cross-verification for moonlp v1.2.0 SOCP & MISOCP models.
Uses live MoonBit decisions, analytical geometry, SciPy SLSQP, and exhaustive
enumeration of the binary subsets.
"""
import itertools
import json
import math

import numpy as np
from scipy.optimize import minimize

if __package__:
    from . import live_cases
else:
    import live_cases

MU = np.array([0.11, 0.10, 0.06, 0.035, 0.085, 0.055])
SIGMA = np.array([
    [0.0400, 0.0240, 0.0040, -0.0020, 0.0180, 0.0020],
    [0.0240, 0.0484, 0.0035, -0.0015, 0.0160, 0.0050],
    [0.0040, 0.0035, 0.0064, 0.0025, 0.0045, 0.0015],
    [-0.0020, -0.0015, 0.0025, 0.0025, -0.0010, 0.0010],
    [0.0180, 0.0160, 0.0045, -0.0010, 0.0324, 0.0030],
    [0.0020, 0.0050, 0.0015, 0.0010, 0.0030, 0.0225],
])
NAMES = ["US_Eq", "Intl_Eq", "Corp_Bond", "Gov_Bond", "REIT", "Gold"]
ROBUST_KAPPA = 1.5
ROBUST_WEIGHT_CAP = 0.5
PRODUCTION_MEAN = np.array([2.0, 3.0, 1.5])
PRODUCTION_STD = np.array([0.5, 0.8, 0.4])
PRODUCTION_PROFIT = np.array([50.0, 65.0, 45.0])


def check_disk_result(result):
    if result["status"] != "Optimal":
        raise AssertionError(f"Expected an optimal enclosing disk, got {result['status']}")

    cx, cy, radius = (result[key] for key in ("cx", "cy", "radius"))
    if not all(live_cases.is_finite_number(value) for value in (cx, cy, radius)):
        raise AssertionError("Enclosing disk coordinates and radius must be finite numbers")
    if radius < 0:
        raise AssertionError("Enclosing disk radius must be nonnegative")

    points = [(0, 0), (4, 0), (2, 3.5), (1, 1), (3, 1.5), (2, 0.5)]
    tol = 1e-6
    max_excess = max(math.hypot(cx - px, cy - py) - radius for px, py in points)
    if max_excess > tol:
        raise AssertionError(f"Enclosing disk misses a point by {max_excess:.3g}")

    # The first three points form an acute triangle and determine its minimum circle.
    # Equating the squared distances to (0, 0) and (2, 3.5) at x=2 gives y=33/28.
    np.testing.assert_allclose((cx, cy, radius), (2, 33 / 28, 65 / 28), atol=tol, rtol=0)


def verify_smallest_enclosing_disk():
    result = live_cases.run_example_case("disk")
    check_disk_result(result)

    with np.testing.assert_raises(AssertionError):
        live_cases.parse_case_output(json.dumps(result) + "\n\n")
    for field in ("cx", "cy", "radius"):
        with np.testing.assert_raises(AssertionError):
            check_disk_result({**result, field: result[field] + 0.1})
    with np.testing.assert_raises_regex(AssertionError, "misses a point"):
        check_disk_result({**result, "radius": result["radius"] - 1e-4})
    with np.testing.assert_raises_regex(AssertionError, "must be nonnegative"):
        check_disk_result({**result, "radius": -1.0})
    with np.testing.assert_raises(AssertionError):
        check_disk_result({**result, "status": "NumericalError"})
    with np.testing.assert_raises(AssertionError):
        check_disk_result({**result, "radius": math.nan})

    print("[PASS] Live smallest enclosing disk matches the analytical circle and covers all six points")


def robust_portfolio_risk(weights):
    return math.sqrt(float(weights @ SIGMA @ weights))


def check_robust_portfolio_result(result, optimum):
    if result["status"] != "Optimal":
        raise AssertionError(f"Expected an optimal robust portfolio, got {result['status']}")
    values = result["weights"]
    if not isinstance(values, list) or len(values) != len(NAMES) or not all(map(live_cases.is_finite_number, values)):
        raise AssertionError("Expected six finite portfolio weights in asset order")
    risk, objective = result["risk"], result["objective"]
    if not live_cases.is_finite_number(risk) or risk < 0 or not live_cases.is_finite_number(objective):
        raise AssertionError("Expected a finite nonnegative risk and finite objective")

    tol = 1e-6
    weights = np.array(values)
    if np.any(weights < -tol) or np.any(weights > ROBUST_WEIGHT_CAP + tol):
        raise AssertionError("Portfolio weights are outside [0, 0.5]")
    np.testing.assert_allclose(weights.sum(), 1.0, atol=tol, rtol=0, err_msg="Portfolio budget")
    risk_reference = robust_portfolio_risk(weights)
    objective_reference = float(MU @ weights) - ROBUST_KAPPA * risk_reference
    np.testing.assert_allclose(risk, risk_reference, atol=tol, rtol=0, err_msg="Risk from reported weights")
    np.testing.assert_allclose(objective, objective_reference, atol=tol, rtol=0, err_msg="Objective from reported weights")
    np.testing.assert_allclose(objective, optimum, atol=tol, rtol=0, err_msg="Independent SciPy optimum")


def verify_robust_portfolio_socp():
    def obj(w):
        return -(float(MU @ w) - ROBUST_KAPPA * robust_portfolio_risk(w))

    def obj_jac(w):
        vol = max(robust_portfolio_risk(w), 1e-9)
        return -MU + ROBUST_KAPPA * (SIGMA @ w) / vol

    res = minimize(
        obj,
        np.ones(6) / 6.0,
        jac=obj_jac,
        bounds=[(0.0, ROBUST_WEIGHT_CAP)] * len(NAMES),
        constraints=[{"type": "eq", "fun": lambda w: np.sum(w) - 1.0, "jac": lambda w: np.ones(6)}],
        method="SLSQP",
        options={"ftol": 1e-10, "maxiter": 500},
    )
    if not res.success:
        raise AssertionError(res.message)
    result = live_cases.run_example_case("robust-portfolio")
    optimum = -res.fun
    check_robust_portfolio_result(result, optimum)

    reallocated = result["weights"].copy()
    reallocated[0] += 0.01
    reallocated[1] -= 0.01
    for changes in (
        {"weights": reallocated},
        {"weights": [0.6, 0.4, 0.0, 0.0, 0.0, 0.0]},
        {"weights": [0.0] * len(NAMES)},
        {"weights": result["weights"][:-1]},
        {"weights": [None, *result["weights"][1:]]},
        {"risk": result["risk"] + 0.01},
        {"risk": -1.0},
        {"objective": result["objective"] + 0.01},
        {"status": "NumericalError"},
        {"risk": math.nan},
    ):
        with np.testing.assert_raises(AssertionError):
            check_robust_portfolio_result({**result, **changes}, optimum)

    equal_weights = np.ones(6) / 6
    equal_risk = robust_portfolio_risk(equal_weights)
    with np.testing.assert_raises_regex(AssertionError, "Independent SciPy optimum"):
        check_robust_portfolio_result(
            {
                "status": "Optimal",
                "weights": equal_weights.tolist(),
                "risk": equal_risk,
                "objective": float(MU @ equal_weights) - ROBUST_KAPPA * equal_risk,
            },
            optimum,
        )

    print(f"[PASS] Live robust portfolio: objective={result['objective']:.10f}, SciPy={optimum:.10f}")


def verify_vol_capped_cardinality_misocp():
    vol_cap = 0.105
    best_ret = -1e9
    best_sub = None
    for k in range(1, 4):
        for comb in itertools.combinations(range(6), k):
            idx = list(comb)
            sub_mu = MU[idx]
            sub_sig = SIGMA[np.ix_(idx, idx)]
            res = minimize(
                lambda w: -float(sub_mu @ w),
                np.ones(k) / k,
                jac=lambda w: -sub_mu,
                bounds=[(0.1, 0.5)] * k,
                constraints=[
                    {"type": "eq", "fun": lambda w: np.sum(w) - 1.0, "jac": lambda w: np.ones(k)},
                    {
                        "type": "ineq",
                        "fun": lambda w: vol_cap * vol_cap - float(w @ sub_sig @ w),
                        "jac": lambda w: -2.0 * (sub_sig @ w),
                    },
                ],
                method="SLSQP",
                options={"ftol": 1e-10, "maxiter": 500},
            )
            if (
                res.success
                and abs(np.sum(res.x) - 1.0) < 1e-6
                and math.sqrt(max(float(res.x @ sub_sig @ res.x), 0.0)) <= vol_cap + 1e-6
            ):
                ret = float(sub_mu @ res.x)
                if ret > best_ret:
                    best_ret = ret
                    best_sub = ([NAMES[i] for i in idx], [round(float(v), 6) for v in res.x])
    live_cases.require(best_sub is not None, "No feasible reference portfolio")
    print(f"    Exact Vol-Capped MISOCP subset = {list(zip(best_sub[0], best_sub[1]))}")

    def validate(result):
        weights = live_cases.portfolio_weights(result, with_selection=True)
        live_cases.require(robust_portfolio_risk(weights) <= vol_cap + live_cases.FEASIBILITY_TOL, "Volatility cap")
        return live_cases.compare_objective(result, float(MU @ weights), best_ret, tolerance=1e-6)

    low_return = [0.0, 0.0, 0.5, 0.5, 0.0, 0.0]
    live_cases.verify_live_case(
        "vol-capped-misocp", validate, "weights", [0.0] * 6,
        {"weights": low_return, "selected": [0, 0, 1, 1, 0, 0], "objective": float(MU @ low_return)},
        binary_field="selected",
    )


def production_capacity_slack(quantile, quantities):
    return 100.0 - PRODUCTION_MEAN @ quantities - quantile * np.linalg.norm(PRODUCTION_STD * quantities)


def reference_production(z_a):
    def cc_jac(x):
        sigma = np.linalg.norm(PRODUCTION_STD * x)
        if sigma == 0.0:
            return -PRODUCTION_MEAN
        return -PRODUCTION_MEAN - z_a * PRODUCTION_STD ** 2 * x / sigma

    res = minimize(
        lambda x: -float(PRODUCTION_PROFIT @ x) / 100.0,
        np.array([10.0, 10.0, 10.0]),
        jac=lambda x: -PRODUCTION_PROFIT / 100.0,
        bounds=[(0.0, None)] * 3,
        constraints=[
            {"type": "ineq", "fun": lambda x: 40.0 - float(np.sum(x)), "jac": lambda x: -np.ones(3)},
            {"type": "ineq", "fun": lambda x: production_capacity_slack(z_a, x), "jac": cc_jac},
        ],
        method="SLSQP",
        options={"ftol": 1e-10, "maxiter": 500},
    )
    live_cases.require(res.success, str(res.message))
    res.fun *= 100.0
    return res


def verify_chance_constrained_socp():
    quantile = 1.644854
    optimum = -reference_production(quantile).fun

    def validate(result):
        x = live_cases.finite_vector(result, "x", 3)
        tol = live_cases.FEASIBILITY_TOL
        live_cases.require(np.all(x >= -tol), "Production quantities must be nonnegative")
        live_cases.require(x.sum() <= 40.0 + tol, "Production labor limit")
        live_cases.require(production_capacity_slack(quantile, x) >= -tol, "Production chance constraint")
        return live_cases.compare_objective(result, float(PRODUCTION_PROFIT @ x), optimum, tolerance=1e-5)

    live_cases.verify_live_case(
        "chance-constrained", validate, "x", [0.0, 40.0, 0.0],
        {"x": [0.0] * 3, "objective": 0.0},
        infeasible_reason="Production chance constraint",
        infeasible_changes=(
            ({"x": [0.0, 0.0, 41.0]}, "Production labor limit"),
            ({"x": [0.0, -1.0, 0.0]}, "Production quantities must be nonnegative"),
        ),
    )


def verify_rocket_socp_and_misocp():
    steps = 4
    zeros = np.zeros((steps, 2))
    initial_position = np.array([2.0, 1.5])

    def tracking_cost(controls):
        positions, velocities = live_cases.mpc_trajectory(initial_position, controls)
        return live_cases.mpc_tracking_cost(positions, velocities, controls)

    def reference(active):
        def thrust_slack(values):
            return 1.0 - np.sum(values.reshape(steps, 2)[list(active)] ** 2, axis=1)

        # The per-axis velocity limit follows from four half-second unit thrusts.
        res = minimize(
            lambda u: tracking_cost(u.reshape(steps, 2)),
            np.array([-0.4 if t in active else 0.0 for t in range(steps) for _ in range(2)]),
            bounds=[(-1.0, 1.0) if t in active else (0.0, 0.0) for t in range(steps) for _ in range(2)],
            constraints=[{"type": "ineq", "fun": thrust_slack}],
            method="SLSQP",
            options={"ftol": 1e-10, "maxiter": 500},
        )
        live_cases.require(res.success, f"Circular thrust reference for {active}: {res.message}")
        return res.fun

    continuous_optimum = reference(tuple(range(steps)))
    stopped_cost = tracking_cost(zeros)
    switched_optimum, best_active = stopped_cost, ()
    for count in (1, 2):
        for active in itertools.combinations(range(steps), count):
            value = reference(active) + 0.5 * count
            if value < switched_optimum:
                switched_optimum, best_active = value, active
    print(f"    Exact switched circular thrust active steps = {best_active}")

    def validate(result, switched):
        ux = live_cases.finite_vector(result, "ux", steps)
        uy = live_cases.finite_vector(result, "uy", steps)
        controls = np.column_stack((ux, uy))
        thrust_limit = np.ones(steps)
        switching_cost = 0.0
        optimum = continuous_optimum
        if switched:
            burn = live_cases.binary_vector(result, "burn", steps)
            live_cases.require(burn.sum() <= 2, "Circular thrust burn limit")
            thrust_limit = burn
            switching_cost = 0.5 * burn.sum()
            optimum = switched_optimum
        tol = live_cases.FEASIBILITY_TOL
        live_cases.require(np.all(np.hypot(ux, uy) <= thrust_limit + tol), "Circular thrust capability")
        positions, velocities = live_cases.mpc_trajectory(initial_position, controls)
        live_cases.require(np.all(np.abs(velocities) <= 2.0 + tol), "Circular thrust velocity bounds")
        cost = live_cases.mpc_tracking_cost(positions, velocities, controls) + switching_cost
        return live_cases.compare_objective(result, cost, optimum, tolerance=1e-5)

    stopped = {"ux": [0.0] * steps, "uy": [0.0] * steps, "objective": stopped_cost}
    diagonal = {"ux": [0.8, 0.0, 0.0, 0.0], "uy": [0.8, 0.0, 0.0, 0.0]}
    live_cases.verify_live_case(
        "rocket-socp", lambda result: validate(result, False), "ux", [1.1] * steps, stopped,
        other_vector_fields=("uy",),
        infeasible_reason="Circular thrust capability",
        infeasible_changes=((diagonal, "Circular thrust capability"),),
    )
    live_cases.verify_live_case(
        "rocket-misocp", lambda result: validate(result, True), "ux", [1.1] * steps,
        {**stopped, "burn": [0] * steps},
        binary_field="burn",
        other_vector_fields=("uy",),
        infeasible_reason="Circular thrust capability",
        infeasible_changes=(
            ({**diagonal, "burn": [1, 0, 0, 0]}, "Circular thrust capability"),
            ({"burn": [1] * steps}, "Circular thrust burn limit"),
            ({"ux": [0.5, 0.0, 0.0, 0.0], "uy": [0.0] * steps, "burn": [0] * steps}, "Circular thrust capability"),
        ),
    )


if __name__ == "__main__":
    verify_smallest_enclosing_disk()
    verify_robust_portfolio_socp()
    verify_vol_capped_cardinality_misocp()
    verify_chance_constrained_socp()
    verify_rocket_socp_and_misocp()
    print("\nALL 6 SOCP / MISOCP MODELS VERIFIED LIVE")
