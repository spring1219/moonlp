"""
Independent mathematical cross-verification for moonlp v1.2.4 QP & MIQP models.
Uses live MoonBit decisions, NumPy and SciPy, with subset enumeration for MIQP.
"""
import itertools
import sys

try:
    import numpy as np
    from scipy.optimize import minimize
except ImportError:
    print("Install numpy & scipy to run QP/MIQP verification: pip install numpy scipy")
    sys.exit(1)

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


def markowitz_objective(weights):
    return 0.5 * float(weights @ SIGMA @ weights)


def verify_live_markowitz(name, optimum, with_selection=False):
    def validate(result):
        weights = live_cases.portfolio_weights(result, with_selection=with_selection)
        live_cases.require(float(MU @ weights) >= 0.08 - live_cases.FEASIBILITY_TOL, "Minimum portfolio return")
        return live_cases.compare_objective(result, markowitz_objective(weights), optimum, tolerance=1e-7)

    high_variance = [0.5, 0.5, 0.0, 0.0, 0.0, 0.0]
    suboptimal = {"weights": high_variance, "objective": markowitz_objective(np.array(high_variance))}
    if with_selection:
        suboptimal["selected"] = [1, 1, 0, 0, 0, 0]
    live_cases.verify_live_case(
        name, validate, "weights", [0.0] * 6, suboptimal,
        binary_field="selected" if with_selection else None,
    )


def verify_markowitz_qp():
    res = minimize(
        markowitz_objective,
        np.ones(6) / 6.0,
        jac=lambda w: SIGMA @ w,
        bounds=[(0.0, 0.5)] * 6,
        constraints=[
            {"type": "eq", "fun": lambda w: np.sum(w) - 1.0, "jac": lambda w: np.ones(6)},
            {"type": "ineq", "fun": lambda w: float(MU @ w) - 0.08, "jac": lambda w: MU},
        ],
        method="SLSQP",
        options={"ftol": 1e-14, "maxiter": 500},
    )
    live_cases.require(res.success, f"Markowitz reference failed: {res.message}")
    verify_live_markowitz("markowitz-qp", res.fun)


def verify_cardinality_miqp():
    # Exact brute-force enumeration over all subsets of size 1..3
    best_obj = float("inf")
    best_subset = None
    best_w = None
    for k in range(1, 4):
        for comb in itertools.combinations(range(6), k):
            idx = list(comb)
            sub_mu = MU[idx]
            sub_sig = SIGMA[np.ix_(idx, idx)]
            res = minimize(
                lambda w: 0.5 * float(w @ sub_sig @ w),
                np.ones(k) / k,
                jac=lambda w: sub_sig @ w,
                bounds=[(0.1, 0.5)] * k,
                constraints=[
                    {"type": "eq", "fun": lambda w: np.sum(w) - 1.0, "jac": lambda w: np.ones(k)},
                    {"type": "ineq", "fun": lambda w: float(sub_mu @ w) - 0.08, "jac": lambda w: sub_mu},
                ],
                method="SLSQP",
                options={"ftol": 1e-14, "maxiter": 500},
            )
            if res.success and abs(np.sum(res.x) - 1.0) < 1e-7 and float(sub_mu @ res.x) >= 0.08 - 1e-7:
                if res.fun < best_obj:
                    best_obj = res.fun
                    best_subset = [NAMES[i] for i in idx]
                    best_w = res.x
    live_cases.require(best_subset is not None, "No feasible reference subset")
    print(f"    Exact MIQP subset = {list(zip(best_subset, [round(float(v), 6) for v in best_w]))}")
    verify_live_markowitz("cardinality-miqp", best_obj, with_selection=True)


def verify_linear_mpc_qp():
    N = 8
    dt = 0.5
    half_dt2 = 0.5 * dt * dt
    # The reference solves with explicit states. The validator replays from controls.
    q_diag = np.zeros(3 * N)
    for t in range(N):
        q_diag[t] = 20.0 if t == N - 1 else 10.0
        q_diag[N + t] = 4.0 if t == N - 1 else 2.0
        q_diag[2 * N + t] = 0.5

    bounds = [(None, None)] * N + [(-1.5, 1.5)] * N + [(-1.0, 1.0)] * N
    A_eq = []
    b_eq = []
    for t in range(N):
        rp = np.zeros(3 * N)
        rv = np.zeros(3 * N)
        if t == 0:
            rp[0] = 1.0
            rp[2 * N] = -half_dt2
            rv[N] = 1.0
            rv[2 * N] = -dt
            A_eq.extend([rp, rv])
            b_eq.extend([2.0, 0.0])
        else:
            rp[t] = 1.0
            rp[t - 1] = -1.0
            rp[N + t - 1] = -dt
            rp[2 * N + t] = -half_dt2
            rv[N + t] = 1.0
            rv[N + t - 1] = -1.0
            rv[2 * N + t] = -dt
            A_eq.extend([rp, rv])
            b_eq.extend([0.0, 0.0])
    A_eq = np.array(A_eq)
    b_eq = np.array(b_eq)

    res = minimize(
        lambda x: 0.5 * float(np.sum(q_diag * x * x)),
        np.zeros(3 * N),
        jac=lambda x: q_diag * x,
        bounds=bounds,
        constraints=[{"type": "eq", "fun": lambda x: A_eq @ x - b_eq, "jac": lambda x: A_eq}],
        method="SLSQP",
        options={"ftol": 1e-14, "maxiter": 1000},
    )
    live_cases.require(res.success, str(res.message))

    def tracking_cost(controls):
        positions, velocities = live_cases.mpc_trajectory(2.0, controls)
        tol = live_cases.FEASIBILITY_TOL
        live_cases.require(np.all(np.abs(controls) <= 1.0 + tol), "Linear MPC control bounds")
        live_cases.require(np.all(np.abs(velocities) <= 1.5 + tol), "Linear MPC velocity bounds")
        return live_cases.mpc_tracking_cost(positions, velocities, controls)

    def validate(result):
        controls = live_cases.finite_vector(result, "u", N)
        return live_cases.compare_objective(result, tracking_cost(controls), res.fun, tolerance=1e-6)

    live_cases.verify_live_case(
        "linear-mpc", validate, "u", [1.0] * N,
        {"u": [0.0] * N, "objective": tracking_cost(np.zeros(N))},
        infeasible_reason="Linear MPC velocity bounds",
        infeasible_changes=(({"u": [1.1] + [0.0] * (N - 1)}, "Linear MPC control bounds"),),
    )


def verify_svm_dual_qp():
    xs = np.array([
        [2.0, 2.5], [2.5, 1.8], [3.0, 3.0], [1.6, 2.2],
        [-2.0, -2.2], [-1.5, -2.6], [-2.8, -1.8], [-1.2, -1.5],
    ])
    ys = np.array([1.0, 1.0, 1.0, 1.0, -1.0, -1.0, -1.0, -1.0])
    K = np.outer(ys, ys) * (xs @ xs.T)

    def objective(alpha):
        return 0.5 * float(alpha @ K @ alpha) - float(alpha.sum())

    res = minimize(
        objective,
        np.zeros(8),
        jac=lambda a: K @ a - np.ones(8),
        bounds=[(0.0, 10.0)] * 8,
        constraints=[{"type": "eq", "fun": lambda a: float(ys @ a), "jac": lambda a: ys}],
        method="SLSQP",
        options={"ftol": 1e-14, "maxiter": 500},
    )
    live_cases.require(res.success, str(res.message))

    def validate(result):
        alpha = live_cases.finite_vector(result, "alpha", len(ys))
        tol = live_cases.FEASIBILITY_TOL
        live_cases.require(np.all((alpha >= -tol) & (alpha <= 10.0 + tol)), "SVM alpha bounds")
        live_cases.require(abs(float(ys @ alpha)) <= tol, "SVM label balance")
        return live_cases.compare_objective(result, objective(alpha), res.fun, tolerance=1e-7)

    live_cases.verify_live_case(
        "svm-dual", validate, "alpha", [1.0] + [0.0] * 7,
        {"alpha": [0.0] * 8, "objective": objective(np.zeros(8))},
        infeasible_reason="SVM label balance",
        infeasible_changes=(({"alpha": [11.0] * 8}, "SVM alpha bounds"),),
    )


def verify_unit_commitment_miqp():
    p_min = np.array([30.0, 20.0, 15.0, 10.0, 5.0])
    p_max = np.array([80.0, 60.0, 50.0, 40.0, 30.0])
    a = np.array([0.008, 0.012, 0.018, 0.025, 0.032])
    b = np.array([18.0, 22.0, 26.0, 31.0, 35.0])
    c = np.array([220.0, 140.0, 90.0, 55.0, 35.0])
    best = float("inf")
    best_u = None
    for mask in range(1, 32):
        idx = [g for g in range(5) if (mask >> g) & 1]
        if np.sum(p_max[idx]) < 160.0 or np.sum(p_min[idx]) > 140.0:
            continue
        k = len(idx)
        ai, bi, ci = a[idx], b[idx], float(np.sum(c[idx]))
        res = minimize(
            lambda p: float(np.sum(ai * p * p + bi * p)) + ci,
            p_min[idx],
            jac=lambda p: 2.0 * ai * p + bi,
            bounds=[(float(p_min[g]), float(p_max[g])) for g in idx],
            constraints=[{"type": "eq", "fun": lambda p: np.sum(p) - 140.0, "jac": lambda p: np.ones(k)}],
            method="SLSQP",
            options={"ftol": 1e-14, "maxiter": 500},
        )
        if res.success and abs(np.sum(res.x) - 140.0) < 1e-6 and res.fun < best:
            best = res.fun
            best_u = (idx, res.x)
    live_cases.require(best_u is not None, "No feasible reference unit schedule")
    print(f"    Exact UC-MIQP units = {[(i, round(float(v), 4)) for i, v in zip(best_u[0], best_u[1])]}")

    def cost(dispatch, on):
        return float(a @ (dispatch * dispatch) + b @ dispatch + c @ on)

    def validate(result):
        dispatch = live_cases.finite_vector(result, "dispatch", 5)
        on = live_cases.binary_vector(result, "on", 5)
        tol = live_cases.FEASIBILITY_TOL
        live_cases.require(np.all(dispatch >= p_min * on - tol), "Minimum dispatch by commitment")
        live_cases.require(np.all(dispatch <= p_max * on + tol), "Maximum dispatch by commitment")
        live_cases.require(abs(dispatch.sum() - 140.0) <= tol, "Power balance")
        live_cases.require(float(p_max @ on) >= 160.0 - tol, "Spinning reserve")
        return live_cases.compare_objective(result, cost(dispatch, on), best, tolerance=1e-5)

    alternate_dispatch = [70.0, 60.0, 0.0, 0.0, 10.0]
    alternate_on = [1, 1, 0, 0, 1]
    live_cases.verify_live_case(
        "unit-commitment", validate, "dispatch", [0.0] * 5,
        {"dispatch": alternate_dispatch, "on": alternate_on,
         "objective": cost(np.array(alternate_dispatch), np.array(alternate_on))},
        binary_field="on",
    )


def verify_best_subset_ridge_miqp():
    X = np.array([
        [1.0, 0.8, -0.3, 0.5, 0.4],
        [2.0, 1.5, 0.4, -1.0, -0.2],
        [-1.5, -1.1, 0.9, 1.2, 0.7],
        [0.5, 0.6, -1.2, 2.0, -0.5],
        [-2.0, -1.7, 0.2, -1.5, 0.9],
        [1.8, 1.2, 1.1, 0.8, -0.8],
        [-0.7, -0.4, -0.8, 1.7, 0.3],
        [1.2, 1.1, 0.5, -2.2, -0.6],
    ])
    y = np.array([1.62, 6.78, -5.88, -2.37, -2.31, 3.09, -4.83, 6.95])
    lam = 0.05
    big_m = 10.0

    def loss(beta, design=X):
        residual = design @ beta - y
        return 0.5 * float(residual @ residual + lam * (beta @ beta))

    zero_beta = np.zeros(5)
    best = loss(zero_beta)
    best_comb = ([], [])
    for k in range(1, 3):
        for comb in itertools.combinations(range(5), k):
            idx = list(comb)
            Xs = X[:, idx]
            beta = np.linalg.solve(Xs.T @ Xs + lam * np.eye(k), Xs.T @ y)
            live_cases.require(np.all(np.abs(beta) <= big_m), "Reference ridge subset exceeded coefficient bounds")
            value = loss(beta, Xs)
            if value < best:
                best = value
                best_comb = (idx, beta)
    print(f"    Exact Best-Subset Ridge support = {best_comb[0]}, beta = {[round(float(v), 6) for v in best_comb[1]]}")

    def validate(result):
        beta = live_cases.finite_vector(result, "beta", 5)
        selected = live_cases.binary_vector(result, "selected", 5)
        live_cases.require(selected.sum() <= 2, "Ridge feature cardinality")
        live_cases.require(np.all(np.abs(beta) <= big_m * selected + live_cases.FEASIBILITY_TOL), "Feature and selection linkage")
        return live_cases.compare_objective(result, loss(beta), best, tolerance=1e-7)

    live_cases.verify_live_case(
        "sparse-ridge", validate, "beta", [big_m + 1.0] * 5,
        {"beta": zero_beta.tolist(), "selected": [0] * 5, "objective": loss(zero_beta)},
        binary_field="selected",
    )


def verify_hybrid_mpc_miqp():
    steps = 5
    zeros = np.zeros(steps)

    def tracking_cost(controls, fire):
        positions, velocities = live_cases.mpc_trajectory(2.0, -controls)
        return live_cases.mpc_tracking_cost(positions, velocities, controls) + 0.2 * float(fire.sum())

    zero_cost = tracking_cost(zeros, zeros)
    best, best_fire, best_controls = zero_cost, zeros, zeros
    # At most three firings of at most one unit imply |v| <= 1.5 < 2.
    for count in range(1, 4):
        for active in itertools.combinations(range(steps), count):
            fire = np.zeros(steps)
            fire[list(active)] = 1.0
            res = minimize(
                lambda u: tracking_cost(u, fire),
                0.6 * fire,
                bounds=[(0.3, 1.0) if enabled else (0.0, 0.0) for enabled in fire],
                method="SLSQP",
                options={"ftol": 1e-12, "maxiter": 500},
            )
            live_cases.require(res.success, f"Hybrid MPC reference for {active}: {res.message}")
            if res.fun < best:
                best, best_fire, best_controls = res.fun, fire, res.x
    print(f"    Exact Hybrid MPC firing = {best_fire.astype(int)}, u={np.round(best_controls, 4)}")

    def validate(result):
        controls = live_cases.finite_vector(result, "u", steps)
        fire = live_cases.binary_vector(result, "fire", steps)
        tol = live_cases.FEASIBILITY_TOL
        live_cases.require(fire.sum() <= 3, "Hybrid MPC firing limit")
        live_cases.require(np.all(controls >= 0.3 * fire - tol), "Hybrid MPC minimum impulse")
        live_cases.require(np.all(controls <= fire + tol), "Hybrid MPC firing linkage")
        positions, velocities = live_cases.mpc_trajectory(2.0, -controls)
        live_cases.require(np.all(np.abs(velocities) <= 2.0 + tol), "Hybrid MPC velocity bounds")
        cost = live_cases.mpc_tracking_cost(positions, velocities, controls) + 0.2 * fire.sum()
        return live_cases.compare_objective(result, cost, best, tolerance=1e-5)

    live_cases.verify_live_case(
        "hybrid-mpc", validate, "u", [1.1] * steps,
        {"u": zeros.tolist(), "fire": zeros.tolist(), "objective": zero_cost},
        binary_field="fire",
        infeasible_reason="Hybrid MPC firing linkage",
        infeasible_changes=(
            ({"fire": [1] * steps}, "Hybrid MPC firing limit"),
            ({"u": [0.1, 0, 0, 0, 0], "fire": [1, 0, 0, 0, 0]}, "Hybrid MPC minimum impulse"),
            ({"u": [0.3, 0, 0, 0, 0], "fire": zeros.tolist()}, "Hybrid MPC firing linkage"),
        ),
    )


if __name__ == "__main__":
    verify_markowitz_qp()
    verify_cardinality_miqp()
    verify_linear_mpc_qp()
    verify_svm_dual_qp()
    verify_unit_commitment_miqp()
    verify_best_subset_ridge_miqp()
    verify_hybrid_mpc_miqp()
    print("\nALL 7 QP/MIQP MODELS VERIFIED LIVE")
