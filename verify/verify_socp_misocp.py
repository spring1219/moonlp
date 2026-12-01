"""
Independent mathematical cross-verification for moonlp v1.2.0 SOCP & MISOCP models.
Uses SciPy SLSQP (with exact analytical Jacobians for portable convergence across SciPy versions)
+ exact combinatorial enumeration over all binary subsets to cross-check recorded objectives.
The enclosing disk and robust portfolio are solved live and checked independently.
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


def check(label, got, expected, tol=1e-5):
    err = abs(got - expected)
    status = "PASS" if err <= tol else "FAIL"
    print(f"[{status}] {label}: ref={got:.10f}, moonlp={expected:.10f}, |diff|={err:.2e}")
    live_cases.require(err <= tol, f"Mismatch on {label}: {got} vs {expected}")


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


def reference_production(z_a):
    mean = np.array([2.0, 3.0, 1.5])
    std = np.array([0.5, 0.8, 0.4])
    std2 = std * std
    profit = np.array([50.0, 65.0, 45.0])

    def cc_fun(x):
        s = math.sqrt(max(float(np.sum(std2 * x * x)), 1e-18))
        return 100.0 - float(mean @ x) - z_a * s

    def cc_jac(x):
        s = math.sqrt(max(float(np.sum(std2 * x * x)), 1e-18))
        return -mean - z_a * (std2 * x) / s

    res = minimize(
        lambda x: -float(profit @ x) / 100.0,
        np.array([10.0, 10.0, 10.0]),
        jac=lambda x: -profit / 100.0,
        bounds=[(0.0, None)] * 3,
        constraints=[
            {"type": "ineq", "fun": lambda x: 40.0 - float(np.sum(x)), "jac": lambda x: -np.ones(3)},
            {"type": "ineq", "fun": cc_fun, "jac": cc_jac},
        ],
        method="SLSQP",
        options={"ftol": 1e-10, "maxiter": 500},
    )
    live_cases.require(res.success, str(res.message))
    res.fun *= 100.0
    return res


def verify_chance_constrained_socp():
    res = reference_production(1.644854)
    mean = np.array([2.0, 3.0, 1.5])
    std2 = np.square([0.5, 0.8, 0.4])
    sigma_x = math.sqrt(float(np.sum(std2 * res.x * res.x)))
    z_score = (100.0 - float(mean @ res.x)) / sigma_x
    exceed_prob = 0.5 * math.erfc(z_score / math.sqrt(2.0))
    print(f"    95% Chance-Constrained x = {np.round(res.x, 4)}, exceedance prob = {exceed_prob * 100:.4f}% (vs 50.00% for LP)")
    check("95% Gaussian Chance-Constrained SOCP", -res.fun, 2046.9776935197942, tol=1e-5)


def eval_rocket_cost(u_seq, active_z=None):
    N = 4
    dt, h2 = 0.5, 0.125
    px, py, vx, vy = 2.0, 1.5, 0.0, 0.0
    cost = 0.5 * sum(active_z) if active_z is not None else 0.0
    for t in range(N):
        ux, uy = u_seq[2 * t], u_seq[2 * t + 1]
        px = px + dt * vx + h2 * ux
        py = py + dt * vy + h2 * uy
        vx = vx + dt * ux
        vy = vy + dt * uy
        qp = 20.0 if t == N - 1 else 10.0
        qv = 4.0 if t == N - 1 else 2.0
        cost += 0.5 * (qp * (px * px + py * py) + qv * (vx * vx + vy * vy))
        cost += 0.25 * (ux * ux + uy * uy)
    return cost


def verify_rocket_socp_and_misocp():
    # Continuous 4-step circular-thrust SOCP
    cons = [{"type": "ineq", "fun": lambda u, t=t: 1.0 - (u[2 * t] ** 2 + u[2 * t + 1] ** 2)} for t in range(4)]
    res = minimize(
        eval_rocket_cost,
        np.full(8, -0.4),
        bounds=[(-1.0, 1.0)] * 8,
        constraints=cons,
        method="SLSQP",
        options={"ftol": 1e-10, "maxiter": 500},
    )
    live_cases.require(res.success, str(res.message))
    check("2D Isotropic Circular-Thrust Rocket SOCP (N=4)", res.fun, 69.74245692941984, tol=1e-5)

    # Exact brute-force over all <=2-burn binary schedules (11 schedules)
    best = float("inf")
    best_z = None
    for mask in range(16):
        z = [(mask >> t) & 1 for t in range(4)]
        if sum(z) > 2:
            continue
        bnds = [(-1.0, 1.0) if z[t] else (0.0, 0.0) for t in range(4) for _ in range(2)]
        x0 = np.array([-0.4 if z[t] else 0.0 for t in range(4) for _ in range(2)])
        res_s = minimize(
            lambda u, z=z: eval_rocket_cost(u, z),
            x0,
            bounds=bnds,
            constraints=cons,
            method="SLSQP",
            options={"ftol": 1e-10, "maxiter": 500},
        )
        if res_s.success and res_s.fun < best:
            best = res_s.fun
            best_z = z
    print(f"    Exact Switched 2D Rocket burn schedule = z={best_z}")
    check("2D Switched Circular-Thrust Rocket MISOCP (<=2 burns)", best, 75.20312590949864, tol=1e-5)


if __name__ == "__main__":
    verify_smallest_enclosing_disk()
    verify_robust_portfolio_socp()
    verify_vol_capped_cardinality_misocp()
    verify_chance_constrained_socp()
    verify_rocket_socp_and_misocp()
    print("\nALL 6 SOCP / MISOCP MODELS VERIFIED (3 LIVE, 3 RECORDED)")
