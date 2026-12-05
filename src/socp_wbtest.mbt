///|
/// Comprehensive Second-Order Cone (SOCP), Quadratically Constrained (QCQP),
/// and Mixed-Integer Second-Order Cone (MISOCP) Verification Suite (v2.0.0).

///|
test "77. [v2.0 SOCP] Smallest Enclosing Disk (analytical circumcircle + Conic KKT Certificate)" {
  let m = build_smallest_enclosing_disk_socp()
  let (sol, cert) = m.solve_socp_certified()
  assert_eq(sol.status, Optimal)
  assert_true(m.verify_solution(sol, tol=1.0e-6))
  assert_true(cert.certified_optimal)
  assert_true(cert.duality_gap < 1.0e-5)

  // Analytical circumcircle of (0,0), (4,0), (2,3.5):
  // center = (2.0, (3.5^2 - 2^2)/(2*3.5)) = (2.0, 8.25/7.0) = (2.0, 1.1785714285714286)
  // radius = 3.5 - 8.25/7.0 = 16.25/7.0 = 2.3214285714285716
  assert_approx(sol.primal[0], 2.0, 1.0e-6)
  assert_approx(sol.primal[1], 8.25 / 7.0, 1.0e-6)
  assert_approx(sol.primal[2], 16.25 / 7.0, 1.0e-6)
  assert_approx(sol.objective, 16.25 / 7.0, 1.0e-6)
}

///|
test "78. [v2.0 QCQP] Convex quadratic constraint auto-lifted via add_quad_constraint" {
  // max 3 x + 4 y  s.t.  x^2 + y^2 <= 25  (circle of radius 5!)
  // Analytical optimum: (3, 4), obj = 25.0
  let m = Model::new(Maximize)
  let x = m.add_continuous_var("x", lb=-1.0e300, ub=1.0e300, obj=3.0)
  let y = m.add_continuous_var("y", lb=-1.0e300, ub=1.0e300, obj=4.0)
  let ok = m.add_quad_constraint(
    "disk",
    [x, y],
    [[1.0, 0.0], [0.0, 1.0]],
    LinearExpr::zero(),
    25.0,
    half=false,
  )
  assert_true(ok)
  let (sol, cert) = m.solve_socp_certified()
  assert_eq(sol.status, Optimal)
  assert_approx(sol.primal[0], 3.0, 1.0e-6)
  assert_approx(sol.primal[1], 4.0, 1.0e-6)
  assert_approx(sol.objective, 25.0, 1.0e-6)
  assert_true(cert.certified_optimal)

  // Non-convex quadratic constraint must be rejected cleanly by add_quad_constraint
  let bad = m.add_quad_constraint(
    "nonconvex",
    [x, y],
    [[1.0, 0.0], [0.0, -1.0]],
    LinearExpr::zero(),
    1.0,
    half=false,
  )
  assert_false(bad)
}

///|
test "79. [v2.0 SOCP] Disjoint Second-Order Cones detected as Infeasible via Conic Farkas" {
  // ||(x, y) - (0, 0)||_2 <= 1  AND  ||(x, y) - (5, 0)||_2 <= 1  (linearly feasible, conically infeasible!)
  let m = Model::new(Minimize)
  let x = m.add_continuous_var("x", lb=-10.0, ub=10.0, obj=1.0)
  let y = m.add_continuous_var("y", lb=-10.0, ub=10.0)
  m.add_soc_constraint(
    "ball1",
    [LinearExpr::from_var(x), LinearExpr::from_var(y)],
    LinearExpr::zero().add_const(1.0),
  )
  m.add_soc_constraint(
    "ball2",
    [LinearExpr::from_var(x).add_const(-5.0), LinearExpr::from_var(y)],
    LinearExpr::zero().add_const(1.0),
  )
  assert_eq(m.solve().status, Infeasible)
}

///|
test "80. [v2.0 SOCP Model] Robust Ellipsoidal-Uncertainty Portfolio Optimization" {
  let m = build_robust_portfolio_socp(kappa=1.5, max_weight=0.5)
  let (sol, cert) = m.solve_socp_certified()
  assert_eq(sol.status, Optimal)
  assert_true(m.verify_solution(sol, tol=1.0e-6))
  assert_true(cert.certified_optimal)
  assert_true(cert.duality_gap < 1.0e-5)

  // Tighter uncertainty (higher kappa) must yield lower robust worst-case return
  let m_strict = build_robust_portfolio_socp(kappa=2.5, max_weight=0.5)
  let s_strict = m_strict.solve()
  assert_eq(s_strict.status, Optimal)
  assert_true(s_strict.objective < sol.objective)
}

///|
test "81. [v2.0 MISOCP Model] Volatility-Capped Cardinality-Constrained Portfolio (max 3 assets, vol <= 10.5%)" {
  let m = build_vol_capped_cardinality_misocp(
    max_assets=3,
    vol_cap=0.105,
    min_weight=0.1,
    max_weight=0.5,
  )
  let sol = m.solve()
  assert_eq(sol.status, Optimal)
  assert_true(m.verify_solution(sol, tol=1.0e-5))
  assert_true(sol.mip_gap <= 1.0e-4)

  let mut active = 0
  let mut wsum = 0.0
  for i = 0; i < 6; i = i + 1 {
    wsum = wsum + sol.primal[i]
    if sol.primal[6 + i] > 0.5 {
      active = active + 1
      assert_true(sol.primal[i] >= 0.1 - 1.0e-5)
    } else {
      assert_true(sol.primal[i].abs() <= 1.0e-5)
    }
  }
  assert_true(active <= 3)
  assert_approx(wsum, 1.0, 1.0e-5)
  assert_true(sol.objective > 0.08)
}

///|
test "82. [v2.0 SOCP Model] 95% Gaussian Chance-Constrained Production Planning" {
  let m = build_chance_constrained_socp(z_alpha=1.644854)
  let (sol, cert) = m.solve_socp_certified()
  assert_eq(sol.status, Optimal)
  assert_true(m.verify_solution(sol, tol=1.0e-5))
  assert_true(cert.certified_optimal)

  // Deterministic (z_alpha = 0) ignores uncertainty and achieves strictly higher optimistic profit
  let m_det = build_chance_constrained_socp(z_alpha=0.0)
  let s_det = m_det.solve()
  assert_eq(s_det.status, Optimal)
  assert_true(sol.objective < s_det.objective)
}

///|
test "83. [v2.0 SOCP & MISOCP Model] 2D Isotropic Circular-Thrust Rocket Guidance (continuous & switched)" {
  // 1) Continuous 2D isotropic circular-thrust MPC (quad objective + 4 Lorentz cones)
  let m_cont = build_isotropic_thrust_mpc_socp(horizon=4, u_max=1.0)
  let s_cont = m_cont.solve()
  assert_eq(s_cont.status, Optimal)
  assert_true(m_cont.verify_solution(s_cont, tol=1.0e-5))
  // Verify exact circular norm ||(ux_t, uy_t)||_2 <= 1.0 at every step
  for t = 0; t < 4; t = t + 1 {
    let ux = s_cont.primal[16 + 2 * t]
    let uy = s_cont.primal[16 + 2 * t + 1]
    assert_true(d_sqrt(ux * ux + uy * uy) <= 1.0 + 1.0e-5)
  }

  // 2) Switched 2D circular-thrust MISOCP (at most 2 engine burns out of 4 steps!)
  let m_sw = build_switched_isotropic_mpc_misocp(
    horizon=4,
    max_burns=2,
    u_max=1.0,
  )
  let s_sw = m_sw.solve()
  assert_eq(s_sw.status, Optimal)
  assert_true(m_sw.verify_solution(s_sw, tol=1.0e-5))
  assert_true(s_sw.mip_gap <= 1.0e-4)
  let mut burns = 0
  for t = 0; t < 4; t = t + 1 {
    let ux = s_sw.primal[16 + 2 * t]
    let uy = s_sw.primal[16 + 2 * t + 1]
    let zt = s_sw.primal[24 + t]
    let nrm = d_sqrt(ux * ux + uy * uy)
    if zt > 0.5 {
      burns = burns + 1
      assert_true(nrm <= 1.0 + 1.0e-5)
    } else {
      assert_true(nrm <= 1.0e-5)
    }
  }
  assert_true(burns <= 2 && burns >= 1)
  // Restricted 2-burn switched cost must exceed unrestricted 4-burn continuous cost
  assert_true(s_sw.objective > s_cont.objective)
}

///|
test "84. [v1.1 Rotated SOC] Hyperbolic geometric-mean maximization via add_rotated_soc_constraint" {
  // max t  s.t.  2 * x * y >= (sqrt(2) * t)^2  <=>  x * y >= t^2,  x + 2 y = 12, x, y, t >= 0
  // Analytical optimum: x = 6, y = 3, t = sqrt(18) = 4.242640687119285
  let m = Model::new(Maximize)
  let x = m.add_continuous_var("x", lb=0.0)
  let y = m.add_continuous_var("y", lb=0.0)
  let t = m.add_continuous_var("t", lb=0.0, obj=1.0)
  m.add_constraint(
    "budget",
    [{ var_id: x, coeff: 1.0, }, { var_id: y, coeff: 2.0, }],
    Eq,
    12.0,
  )
  m.add_rotated_soc_constraint(
    "geom_mean",
    [LinearExpr::from_var(t, coeff=d_sqrt(2.0))],
    LinearExpr::from_var(x),
    LinearExpr::from_var(y),
  )
  let (sol, cert) = m.solve_socp_certified()
  assert_eq(sol.status, Optimal)
  assert_approx(sol.primal[0], 6.0, 1.0e-5)
  assert_approx(sol.primal[1], 3.0, 1.0e-5)
  assert_approx(sol.objective, d_sqrt(18.0), 1.0e-5)
  assert_true(cert.certified_optimal)
  assert_true(cert.duality_gap < 1.0e-5)
}

///|
test "85. [v1.1 Wolfe-Conic KKT] True strong-duality certification on simultaneous Quad Obj + SOC" {
  // 2D Isotropic Circular-Thrust Rocket Guidance has BOTH quadratic LQR objective AND 4 Lorentz cones
  let m = build_isotropic_thrust_mpc_socp(horizon=4, u_max=1.0)
  let (sol, cert) = m.solve_socp_certified(cert_tol=1.0e-4)
  assert_eq(sol.status, Optimal)
  assert_true(cert.certified_optimal)
  assert_true(cert.primal_feasible)
  assert_true(cert.dual_conic_feasible)
  assert_true(cert.duality_gap < 1.0e-3)
  assert_approx(cert.primal_objective, cert.dual_objective, 1.0e-3)
}

///|
test "86. [v1.1 QCP .lp & Edge Cases] CPLEX QCP parser, pure-SOC (m_lin == 0), and empty-norm cone" {
  // 1) CPLEX .lp with quadratic constraint `[ x ^ 2 + y ^ 2 ] <= 25`
  let qcp_text =
    #|Maximize
    #|  obj: 3 x + 4 y
    #|Subject To
    #|  disk: [ x ^ 2 + y ^ 2 ] <= 25
    #|Bounds
    #|  x free
    #|  y free
    #|End
  let qm = parse_lp(qcp_text)
  let (qsol, qcert) = qm.solve_socp_certified()
  assert_eq(qsol.status, Optimal)
  assert_approx(qsol.objective, 25.0, 1.0e-5)
  assert_true(qcert.certified_optimal)

  // 2) Pure-SOC with zero linear inequalities (m_lin == 0): max x + 2y s.t. ||[x, y]||_2 <= 5
  let pure = Model::new(Maximize)
  let px = pure.add_continuous_var("x", lb=-1.0e300, ub=1.0e300, obj=1.0)
  let py = pure.add_continuous_var("y", lb=-1.0e300, ub=1.0e300, obj=2.0)
  pure.add_soc_constraint(
    "ball",
    [LinearExpr::from_var(px), LinearExpr::from_var(py)],
    LinearExpr::zero().add_const(5.0),
  )
  let (psol, pcert) = pure.solve_socp_certified()
  assert_eq(psol.status, Optimal)
  assert_approx(psol.objective, 5.0 * d_sqrt(5.0), 1.0e-5)
  assert_true(pcert.certified_optimal)

  // 3) Empty-norm SOC (||[]||_2 <= 10 - x <=> x <= 10) promoted cleanly to linear inequality
  let deg = Model::new(Maximize)
  let dx = deg.add_continuous_var("x", lb=0.0, obj=3.0)
  deg.add_soc_constraint(
    "empty_norm",
    [],
    LinearExpr::zero().add_const(10.0).add_term(dx, -1.0),
  )
  let (dsol, dcert) = deg.solve_socp_certified()
  assert_eq(dsol.status, Optimal)
  assert_approx(dsol.primal[0], 10.0, 1.0e-5)
  assert_approx(dsol.objective, 30.0, 1.0e-5)
  assert_true(dcert.certified_optimal)
}

///|
test "Test 87: CPLEX QCP .lp lossless round-trip & explicit rejection of non-QCP SOC exports" {
  // 1) Round-trip max 3x + 4y s.t. x^2 + y^2 <= 25 (free x, y) -> export -> re-parse -> solve == 25.0
  let lp_src =
    #|Maximize
    #|  obj: 3 x + 4 y
    #|Subject To
    #|  disk: [ x ^ 2 + y ^ 2 ] <= 25
    #|Bounds
    #|  x free
    #|  y free
    #|End
  let m1 = parse_lp(lp_src)
  let s1 = m1.solve()
  assert_eq(s1.status, Optimal)
  assert_approx(s1.objective, 25.0, 1.0e-5)

  let exported = m1.to_lp_string()
  let m2 = parse_lp(exported)
  let s2 = m2.solve()
  assert_eq(s2.status, Optimal)
  assert_approx(s2.objective, 25.0, 1.0e-5)
  assert_approx(s2.primal[0], 3.0, 1.0e-4)
  assert_approx(s2.primal[1], 4.0, 1.0e-4)

  // 2) Round-trip QCP with linear terms: max x + y s.t. 2 x + [ x ^ 2 + y ^ 2 ] <= 24
  //    <=> (x + 1)^2 + y^2 <= 25, max x + y = -1 + 5*sqrt(2)
  let lp_lin_qcp =
    #|Maximize
    #|  obj: x + y
    #|Subject To
    #|  ball: 2 x + [ x ^ 2 + y ^ 2 ] <= 24
    #|Bounds
    #|  x free
    #|  y free
    #|End
  let mq1 = parse_lp(lp_lin_qcp)
  let mq2 = parse_lp(mq1.to_lp_string())
  let sq2 = mq2.solve()
  assert_eq(sq2.status, Optimal)
  assert_approx(sq2.objective, -1.0 + 5.0 * d_sqrt(2.0), 1.0e-4)

  // 3) General Lorentz cone (variable RHS ||x - p||_2 <= r) MUST be explicitly rejected, never silently dropped
  let disk_socp = build_smallest_enclosing_disk_socp()
  let lp_res = disk_socp.to_lp_string_checked()
  assert_true(lp_res is Err(_))
  let mps_res = disk_socp.to_mps_string_checked()
  assert_true(mps_res is Err(_))
}

///|
test "Test 88: Large-radius bounded SOCP (1e10) never misclassified as Unbounded + verified conic recession ray" {
  // 1) Bounded large-radius disk: max 3x + 4y s.t. ||(x, y)||_2 <= 1e10 (exact opt = 5e10)
  //    Must NEVER falsely report Unbounded!
  let big = Model::new(Maximize)
  let x = big.add_continuous_var("x", lb=-1.0e300, ub=1.0e300, obj=3.0)
  let y = big.add_continuous_var("y", lb=-1.0e300, ub=1.0e300, obj=4.0)
  big.add_soc_constraint(
    "huge_disk",
    [LinearExpr::zero().add_term(x, 1.0), LinearExpr::zero().add_term(y, 1.0)],
    LinearExpr::zero().add_const(1.0e10),
  )
  let bsol = big.solve()
  assert_eq(bsol.status, Optimal)
  let rel_err = (bsol.objective - 5.0e10).abs() / 5.0e10
  assert_true(rel_err < 1.0e-5)

  // 2) Truly unbounded SOCP: max x + y s.t. ||[x - y]||_2 <= x + y, x >= 0, y >= 0
  //    Recession ray d = (1, 1) has c_min^T d = -2 < 0 and ||[0]||_2 <= 2.
  let unb = Model::new(Maximize)
  let ux = unb.add_continuous_var("x", lb=0.0, obj=1.0)
  let uy = unb.add_continuous_var("y", lb=0.0, obj=1.0)
  unb.add_soc_constraint(
    "open_cone",
    [LinearExpr::zero().add_term(ux, 1.0).add_term(uy, -1.0)],
    LinearExpr::zero().add_term(ux, 1.0).add_term(uy, 1.0),
  )
  let usol = unb.solve()
  assert_eq(usol.status, Unbounded)
}

///|
test "uniformly scaled disk keeps its optimum" {
  for scale in [1.0, 1.0e-6] {
    let m = Model::new(Maximize)
    let x = m.add_continuous_var("x", lb=-1.0e300, obj=1.0)
    let y = m.add_continuous_var("y", lb=-1.0e300)
    m.add_soc_constraint("disk", [LinearExpr::zero().add_term(x, scale), LinearExpr::zero().add_term(y, scale)], LinearExpr::zero().add_const(scale))
    let (sol, cert) = m.solve_socp_certified()
    assert_eq(sol.status, Optimal)
    assert_approx(sol.objective, 1.0, 1.0e-6)
    assert_true(cert.certified_optimal)
  }
}

///|
test "checked export rejects an ellipse below QCP reader precision" {
  let m = Model::new(Maximize)
  let x = m.add_continuous_var("x", obj=1.0)
  let y = m.add_continuous_var("y")
  m.add_soc_constraint("ellipse", [LinearExpr::zero().add_term(x, 1.0e-7), LinearExpr::zero().add_term(y, 1.0)], LinearExpr::zero().add_const(1.0))
  assert_true(m.to_lp_string_checked() is Err(_))
}

///|
test "detached conic witness rejects edited primal and cone multipliers" {
  let m = build_chance_constrained_socp()
  let (sol, z) = m.solve_socp_with_duals()
  assert_true(m.verify_socp_certificate(sol, z).certified_optimal)
  assert_false(m.verify_socp_certificate(sol, []).certified_optimal)
  let bad = { ..sol, primal: [0.0, 0.0, 0.0] }
  assert_false(m.verify_socp_certificate(bad, z).certified_optimal)
  z[0][0] = -1.0
  assert_false(m.verify_socp_certificate(sol, z).certified_optimal)
}

///|
test "detached certificate must reject x=2 for abs(x)<=1 at either scale" {
  for s in [1.0, 1.0e-6] {
    let m = Model::new(Maximize)
    let x = m.add_continuous_var("x", obj=1.0)
    m.add_soc_constraint("cap", [LinearExpr::from_var(x, coeff=s)], LinearExpr::zero().add_const(s))
    let (sol, z) = m.solve_socp_with_duals()
    assert_eq(sol.status, Optimal)
    assert_true((sol.objective - 1.0).abs() < 1.0e-6)
    assert_true(m.verify_socp_certificate(sol, z).certified_optimal)
    let edited = { ..sol, primal: [2.0], objective: 2.0 }
    let cert = m.verify_socp_certificate(edited, [[2.0 / s, -1.0 / s]])
    assert_false(cert.certified_optimal)
  }
}

///|
test "all-fixed infeasible cone must stay infeasible after uniform scaling" {
  for s in [1.0, 1.0e-12] {
    let m = Model::new(Maximize)
    let x = m.add_continuous_var("x", lb=2.0, ub=2.0, obj=1.0)
    m.add_soc_constraint("cap", [LinearExpr::from_var(x, coeff=s)], LinearExpr::zero().add_const(s))
    let (sol, z) = m.solve_socp_with_duals()
    assert_eq(sol.status, Infeasible)
    assert_false(m.verify_socp_certificate(sol, z).certified_optimal)
  }
}

///|
test "checked QCP export may reject an ellipse or preserve its feasible set" {
  for epsilon in [1.0e-7, 1.0e-12] {
    let m = Model::new(Minimize)
    let x = m.add_continuous_var("x")
    let y = m.add_continuous_var("y")
    m.add_soc_constraint("ellipse", [LinearExpr::from_var(x).add_term(y, -1.0), LinearExpr::from_var(y, coeff=epsilon)], LinearExpr::zero().add_const(1.0))
    let v = 2.0 / epsilon
    let p = { ..Solution::empty(Optimal, 0, 0), primal: [v, v] }
    assert_false(m.verify_solution(p))
    match m.to_lp_string_checked() {
      Err(_) => ()
      Ok(lp) => assert_false(parse_lp(lp).verify_solution(p))
    }
  }
}

///|
test "checked LP preserves off-axis rank-one strips across scales" {
  let cases = [
    (1.0, 7.0, [1.0], 1.0),
    (1.0, 7.0, [0.125], 0.125),
    (1.0, 7.0, [0.1], 0.1),
    (1.0, -7.0, [-8.0], 8.0),
    (7.0, 1.0, [3.0, -4.0], 5.0),
  ]
  for (a, b, scales, radius) in cases {
    let model = Model::new(Minimize)
    let x = model.add_continuous_var("x", lb=-1.0e300)
    let y = model.add_continuous_var("y", lb=-1.0e300)
    let _ = model.add_continuous_var("unused")
    let rows = scales.map(scale =>
      LinearExpr::from_var(x, coeff=a * scale).add_term(y, b * scale),
    )
    model.add_soc_constraint("strip", rows, LinearExpr::zero().add_const(radius))
    guard model.to_lp_string_checked() is Ok(lp) else { fail("rank-one export rejected") }
    let restored = parse_lp(lp)
    for (point, feasible) in [
      // A nontrivial nullspace ray checks the signs of the cross terms.
      ([2.0 * b, -2.0 * a, 1.0e3], true),
      ([0.5 / a, 0.0, 0.0], true),
      ([1.0 / a, 0.0, 0.0], true),
      ([1.001 / a, 0.0, 0.0], false),
    ] {
      let solution = { ..Solution::empty(Optimal, 0, 0), primal: point }
      assert_eq(model.verify_solution(solution), feasible)
      assert_eq(restored.verify_solution(solution), feasible)
    }
  }
}

///|
test "checked LP rejects rounded-away independent directions and extreme exponents" {
  let model = Model::new(Minimize)
  let x = model.add_continuous_var("x")
  let y = model.add_continuous_var("y")
  let delta = 2.220446049250313e-16
  // Independent over the input Doubles even though the determinant
  // (1+delta)*(1-delta)-1 rounds to zero in ordinary Double arithmetic.
  model.add_soc_constraint(
    "thin",
    [
      LinearExpr::from_var(x, coeff=1.0 + delta).add_term(y, 1.0),
      LinearExpr::from_var(x).add_term(y, 1.0 - delta),
    ],
    LinearExpr::zero().add_const(1.0),
  )
  assert_true(model.to_lp_string_checked() is Err(_))

  for coeff in [1.0e-200, 1.0e-160, 1.0e160, 1.0e200] {
    let extreme = Model::new(Minimize)
    let x = extreme.add_continuous_var("x")
    let y = extreme.add_continuous_var("y")
    // Squaring the coefficient underflows or overflows in the LP QCP matrix.
    extreme.add_soc_constraint(
      "extreme",
      [LinearExpr::from_var(x, coeff~).add_term(y, 1.0)],
      LinearExpr::zero().add_const(1.0),
    )
    assert_true(extreme.to_lp_string_checked() is Err(_))
  }
}

///|
test "checked LP retains rank-one strip boundaries at large binary coordinates" {
  let model = Model::new(Minimize)
  let x = model.add_continuous_var("x", lb=-1.0e300)
  let y = model.add_continuous_var("y", lb=-1.0e300)
  model.add_soc_constraint(
    "strip",
    [LinearExpr::from_var(x).add_term(y, 7.0)],
    LinearExpr::zero().add_const(1.0),
  )
  guard model.to_lp_string_checked() is Ok(lp) else { fail("rank-one export rejected") }
  let restored = parse_lp(lp)
  for power in [24, 40, 44, 48, 50] {
    let binary_coordinate = (1L << power).to_double()
    for y_value in [binary_coordinate, 1.125 * binary_coordinate] {
      for (offset, feasible) in [(-2.0, false), (-1.0, true), (0.0, true), (1.0, true), (2.0, false)] {
        let point = [-7.0 * y_value + offset, y_value]
        let solution = { ..Solution::empty(Optimal, 0, 0), primal: point }
        assert_eq(model.verify_solution(solution), feasible)
        assert_eq(restored.verify_solution(solution), feasible)
      }
    }
  }
}

///|
test "scaled SOCP linear rows retain their optimum and original-unit multipliers" {
  for relation in [Le, Ge, Eq] {
    for scale in [1.0e-9, 1.0, 1.0e9] {
      let minimize = relation == Ge
      let model = Model::new(if minimize { Minimize } else { Maximize })
      let x = model.add_continuous_var("x", ub=2.0, obj=1.0)
      let y = model.add_continuous_var("y", ub=2.0, obj=if minimize { 2.0 } else { 0.0 })
      model.add_constraint(
        "active",
        [{ var_id: x, coeff: scale }, { var_id: y, coeff: scale }],
        relation,
        scale,
      )
      model.add_soc_constraint(
        "inactive",
        [LinearExpr::from_var(x).add_term(y, -1.0)],
        LinearExpr::zero().add_const(2.0),
      )

      let (solution, cones) = model.solve_socp_with_duals()
      assert_eq(solution.status, Optimal)
      assert_approx(solution.objective, 1.0, 1.0e-6)
      assert_approx(solution.primal[0], 1.0, 1.0e-6)
      assert_approx(solution.primal[1], 0.0, 1.0e-6)
      assert_approx(solution.dual[0] * scale, 1.0, 1.0e-6)
      assert_true(model.verify_socp_certificate(solution, cones).certified_optimal)

      let missing_multiplier = { ..solution, dual: [0.0] }
      let rejected = model.verify_socp_certificate(missing_multiplier, cones)
      assert_true(rejected.primal_feasible)
      assert_false(rejected.dual_conic_feasible)
      assert_false(rejected.certified_optimal)
    }
  }
}

///|
test "SOCP certificate rejects scaled primal and dual forgeries" {
  let small = Model::new(Minimize)
  let x = small.add_continuous_var("x", ub=3.0)
  small.add_constraint(
    "cap after duplicate cancellation",
    [
      { var_id: x, coeff: 1.0e9 },
      { var_id: x, coeff: -1.0e9 },
      { var_id: x, coeff: 1.0e-9 },
    ],
    Le,
    1.0e-9,
  )
  small.add_soc_constraint("inactive", [LinearExpr::from_var(x)], LinearExpr::zero().add_const(3.0))
  let infeasible = { ..Solution::empty(Optimal, 0, 0), primal: [2.0], dual: [0.0] }
  let small_cert = small.verify_socp_certificate(infeasible, [[0.0, 0.0]])
  assert_false(small_cert.certified_optimal)
  assert_approx(small_cert.max_primal_violation, 1.0, 1.0e-12)

  for scale in [1.0e-9, 1.0, 1.0e9] {
    let signs = Model::new(Minimize)
    let x = signs.add_continuous_var("x", ub=3.0)
    signs.add_constraint("le", [{ var_id: x, coeff: scale }], Le, scale)
    signs.add_constraint("eq", [{ var_id: x, coeff: scale }], Eq, scale)
    signs.add_soc_constraint("inactive", [LinearExpr::from_var(x)], LinearExpr::zero().add_const(3.0))
    // These two multipliers cancel in the objective and stationarity. The signs still matter.
    let wrong_sign = { ..Solution::empty(Optimal, 0, 0), primal: [1.0], dual: [1.0 / scale, -1.0 / scale] }
    let signs_cert = signs.verify_socp_certificate(wrong_sign, [[0.0, 0.0]])
    assert_true(signs_cert.primal_feasible)
    assert_false(signs_cert.dual_conic_feasible)
    assert_approx(signs_cert.max_dual_violation, 1.0, 1.0e-12)
    assert_approx(signs_cert.duality_gap, 0.0, 1.0e-12)
  }
}

///|
test "SOCP normalization handles fixed variables, canceled rows, and nonfinite arithmetic" {
  for (coeff, rhs) in [(1.0e-9, 1.0e-9), (0.0, -1.0e-9)] {
    let model = Model::new(Minimize)
    let x = model.add_continuous_var("x", lb=2.0, ub=2.0)
    model.add_constraint("infeasible", [{ var_id: x, coeff }], Le, rhs)
    model.add_soc_constraint("inactive", [LinearExpr::from_var(x)], LinearExpr::zero().add_const(3.0))
    assert_eq(model.solve().status, Infeasible)
    let fake = { ..Solution::empty(Optimal, 0, 0), primal: [2.0], dual: [0.0] }
    assert_false(model.verify_socp_certificate(fake, [[0.0, 0.0]]).certified_optimal)
  }

  let canceled = Model::new(Minimize)
  let x = canceled.add_continuous_var("x", lb=2.0, ub=2.0)
  canceled.add_constraint("identity", [{ var_id: x, coeff: 3.0 }, { var_id: x, coeff: -3.0 }], Eq, 0.0)
  canceled.add_soc_constraint("inactive", [LinearExpr::from_var(x)], LinearExpr::zero().add_const(3.0))
  let (fixed, cones) = canceled.solve_socp_with_duals()
  assert_eq(fixed.status, Optimal)
  assert_true(canceled.verify_socp_certificate(fixed, cones).certified_optimal)

  let invalid = Model::new(Minimize)
  let x = invalid.add_continuous_var("x", ub=3.0)
  invalid.add_constraint("overflow", [{ var_id: x, coeff: 1.0e200 }], Le, 1.0e200)
  invalid.add_soc_constraint("inactive", [LinearExpr::from_var(x)], LinearExpr::zero().add_const(3.0))
  let fake = { ..Solution::empty(Optimal, 0, 0), primal: [1.0], dual: [1.0e200] }
  assert_false(invalid.verify_socp_certificate(fake, [[0.0, 0.0]]).certified_optimal)
  let nonfinite = { ..fake, dual: [0.0 / 0.0] }
  assert_false(invalid.verify_socp_certificate(nonfinite, [[0.0, 0.0]]).certified_optimal)
  invalid.add_constraint("bad RHS", [], Eq, 0.0 / 0.0)
  assert_eq(invalid.solve().status, NumericalError)

  let stationarity_overflow = Model::new(Minimize)
  let x = stationarity_overflow.add_continuous_var("x", ub=3.0)
  stationarity_overflow.add_constraint("left", [{ var_id: x, coeff: 1.0 }], Eq, 0.0)
  stationarity_overflow.add_constraint("right", [{ var_id: x, coeff: 1.0 }], Eq, 0.0)
  stationarity_overflow.add_soc_constraint("inactive", [LinearExpr::from_var(x)], LinearExpr::zero().add_const(3.0))
  let oversized = { ..fake, primal: [0.0], dual: [7.0e307, 7.0e307] }
  assert_false(stationarity_overflow.verify_socp_certificate(oversized, [[0.0, 0.0]]).certified_optimal)
}

///|
test "active singleton SOCP rows retain original multipliers after bound presolve" {
  let cases = [
    (Maximize, 1.0, Le, 1.0),
    (Minimize, 1.0, Ge, 1.0),
    (Minimize, -1.0, Le, -1.0),
    (Maximize, -1.0, Ge, -1.0),
  ]
  for (sense, sign, relation, multiplier) in cases {
    for scale in [1.0e-9, 1.0, 1.0e9] {
      let model = Model::new(sense)
      let x = model.add_continuous_var("x", ub=3.0, obj=1.0)
      model.add_constraint("active", [{ var_id: x, coeff: sign * scale }], relation, sign * scale)
      model.add_soc_constraint("inactive", [LinearExpr::from_var(x)], LinearExpr::zero().add_const(2.0))
      let (solution, cones) = model.solve_socp_with_duals()
      assert_eq(solution.status, Optimal)
      assert_approx(solution.primal[0], 1.0, 1.0e-6)
      assert_approx(solution.dual[0] * scale, multiplier, 1.0e-6)
      assert_true(model.verify_socp_certificate(solution, cones).certified_optimal)
    }
  }

  let overlapping = Model::new(Maximize)
  let x = overlapping.add_continuous_var("x", ub=1.0, obj=1.0)
  overlapping.add_constraint("duplicated upper bound", [{ var_id: x, coeff: 1.0e9 }], Le, 1.0e9)
  overlapping.add_soc_constraint("inactive", [LinearExpr::from_var(x)], LinearExpr::zero().add_const(2.0))
  let (solution, cones) = overlapping.solve_socp_with_duals()
  assert_eq(solution.status, Optimal)
  assert_approx(solution.primal[0], 1.0, 1.0e-6)
  assert_true(overlapping.verify_socp_certificate(solution, cones).certified_optimal)
}

///|
test "eliminated SOCP equalities recover multipliers in reverse order" {
  for scale in [1.0e-9, 1.0, 1.0e9] {
    for keep_active in [false, true] {
      let model = Model::new(Maximize)
      let x = model.add_continuous_var("x", ub=3.0, obj=1.0)
      let y = model.add_continuous_var("y", ub=3.0, obj=2.0)
      if keep_active { let _ = model.add_continuous_var("z", ub=2.0, obj=1.0) }
      model.add_constraint("first", [{ var_id: x, coeff: scale }], Eq, scale)
      model.add_constraint(
        "second",
        [{ var_id: x, coeff: scale }, { var_id: y, coeff: scale }],
        Eq,
        2.0 * scale,
      )
      model.add_soc_constraint("inactive", [LinearExpr::from_var(x)], LinearExpr::zero().add_const(3.0))
      let (solution, cones) = model.solve_socp_with_duals()
      assert_eq(solution.status, Optimal)
      assert_approx(solution.primal[0], 1.0, 1.0e-6)
      assert_approx(solution.primal[1], 1.0, 1.0e-6)
      assert_approx(solution.dual[0] * scale, -1.0, 1.0e-6)
      assert_approx(solution.dual[1] * scale, 2.0, 1.0e-6)
      assert_true(model.verify_socp_certificate(solution, cones).certified_optimal)
    }
  }

  let coupled = Model::new(Maximize)
  let x = coupled.add_continuous_var("x", ub=3.0)
  let y = coupled.add_continuous_var("y", ub=3.0, obj=1.0)
  coupled.add_constraint("fixed", [{ var_id: x, coeff: 1.0 }], Eq, 1.0)
  coupled.add_soc_constraint(
    "active",
    [LinearExpr::from_var(x).add_term(y, 1.0)],
    LinearExpr::zero().add_const(2.0),
  )
  let (solution, cones) = coupled.solve_socp_with_duals()
  assert_eq(solution.status, Optimal)
  assert_approx(solution.objective, 1.0, 1.0e-6)
  assert_approx(solution.dual[0], -1.0, 1.0e-6)
  assert_true(coupled.verify_socp_certificate(solution, cones).certified_optimal)
}

///|
test "bounded slender ellipses and slanted cones never misreport Unbounded" {
  // 1) Slender 2D ellipse: max x s.t. ||(1e-10 x, y)||_2 <= 1 (true opt = 1e10)
  let ell = Model::new(Maximize)
  let x1 = ell.add_continuous_var("x", lb=-1.0e308, ub=1.0e308, obj=1.0)
  let y1 = ell.add_continuous_var("y", lb=-1.0e308, ub=1.0e308)
  ell.add_soc_constraint(
    "slender_ellipse",
    [LinearExpr::from_var(x1, coeff=1.0e-10), LinearExpr::from_var(y1)],
    LinearExpr::zero().add_const(1.0),
  )
  let (s_ell, c_ell) = ell.solve_socp_certified()
  assert_eq(s_ell.status, Optimal)
  assert_true(c_ell.certified_optimal)
  assert_true((s_ell.objective - 1.0e10).abs() <= 1.0e5)

  // 2) Extreme slender ellipse ||(1e-15 x, y)||_2 <= 1: never Unbounded
  let ell2 = Model::new(Maximize)
  let x2 = ell2.add_continuous_var("x", lb=-1.0e308, ub=1.0e308, obj=1.0)
  let y2 = ell2.add_continuous_var("y", lb=-1.0e308, ub=1.0e308)
  ell2.add_soc_constraint(
    "extreme_ellipse",
    [LinearExpr::from_var(x2, coeff=1.0e-15), LinearExpr::from_var(y2)],
    LinearExpr::zero().add_const(1.0),
  )
  let (s_ell2, c_ell2) = ell2.solve_socp_certified()
  assert_true(s_ell2.status != Unbounded)
  if s_ell2.status == Optimal {
    assert_true(c_ell2.certified_optimal)
  }

  // 3) Bounded slanted cones ||(x, eps * x)||_2 <= x + 1, x >= 0 (eps = 1e-5 and 1e-100)
  for eps in [1.0e-5, 1.0e-100] {
    let slant = Model::new(Maximize)
    let xs = slant.add_continuous_var("x", lb=0.0, obj=1.0)
    slant.add_soc_constraint(
      "slanted",
      [LinearExpr::from_var(xs), LinearExpr::from_var(xs, coeff=eps)],
      LinearExpr::from_var(xs).add_const(1.0),
    )
    let (s_sl, c_sl) = slant.solve_socp_certified()
    assert_true(s_sl.status != Unbounded)
    if s_sl.status == Optimal {
      assert_true(c_sl.certified_optimal)
    }
  }

  // 4) Bounded mixed linear + SOC with tiny linear slope: 1e-10 x + y <= 1
  let mix = Model::new(Maximize)
  let xm = mix.add_continuous_var("x", lb=0.0, obj=1.0)
  let ym = mix.add_continuous_var("y", lb=0.0)
  mix.add_constraint("tiny_slope", [{ var_id: xm, coeff: 1.0e-10 }, { var_id: ym, coeff: 1.0 }], Le, 1.0)
  mix.add_soc_constraint("ball_y", [LinearExpr::from_var(ym)], LinearExpr::zero().add_const(10.0))
  let (s_mix, c_mix) = mix.solve_socp_certified()
  assert_true(s_mix.status != Unbounded)
  if s_mix.status == Optimal {
    assert_true(c_mix.certified_optimal)
  }
}

///|
test "genuinely unbounded cones stay Unbounded while infeasible cones with rays do not" {
  // 1) Truly unbounded 1D cone: max x s.t. ||x||_2 <= x + 1, x >= 0
  let u1 = Model::new(Maximize)
  let x1 = u1.add_continuous_var("x", lb=0.0, obj=1.0)
  u1.add_soc_constraint("open1d", [LinearExpr::from_var(x1)], LinearExpr::from_var(x1).add_const(1.0))
  assert_eq(u1.solve().status, Unbounded)

  // 2) Truly unbounded 2D cone with orthogonal free variable: max x s.t. ||(x, y)||_2 <= x + 1
  let u2 = Model::new(Maximize)
  let x2 = u2.add_continuous_var("x", lb=0.0, obj=1.0)
  let y2 = u2.add_continuous_var("y", lb=-1.0e308, ub=1.0e308)
  u2.add_soc_constraint(
    "open2d",
    [LinearExpr::from_var(x2), LinearExpr::from_var(y2)],
    LinearExpr::from_var(x2).add_const(1.0),
  )
  assert_eq(u2.solve().status, Unbounded)

  // 3) Strongly infeasible cone that STILL has homogeneous recession ray d = (1):
  //    ||(x, 2)||_2 <= x - 1, x >= 0  (infeasible for all x, must NEVER report Unbounded!)
  let inf_ray = Model::new(Maximize)
  let x3 = inf_ray.add_continuous_var("x", lb=0.0, obj=1.0)
  inf_ray.add_soc_constraint(
    "shifted_infeasible",
    [LinearExpr::from_var(x3), LinearExpr::zero().add_const(2.0)],
    LinearExpr::from_var(x3).add_const(-1.0),
  )
  let s_inf = inf_ray.solve()
  assert_true(s_inf.status != Unbounded)
  assert_true(s_inf.status != Optimal)
}

///|
test "early-stopped SOCP and MISOCP never misreport unconverged iterates as Optimal" {
  // 1) Simple 2D disk: max 3x + 4y s.t. ||(x, y)||_2 <= 5 (true opt = 25)
  let disk = Model::new(Maximize)
  let x = disk.add_continuous_var("x", lb=-1.0e308, ub=1.0e308, obj=3.0)
  let y = disk.add_continuous_var("y", lb=-1.0e308, ub=1.0e308, obj=4.0)
  disk.add_soc_constraint(
    "disk",
    [LinearExpr::from_var(x), LinearExpr::from_var(y)],
    LinearExpr::zero().add_const(5.0),
  )
  for lim in [0, 1, 2] {
    let cfg : SolverConfig = { ..SolverConfig::default(), max_iters: lim }
    let (sol, cert) = disk.solve_socp_certified(config=cfg)
    assert_eq(sol.status, MaxIterations)
    assert_false(cert.certified_optimal)
  }

  // 2) Chance-constrained SOCP early stop
  let cc = build_chance_constrained_socp(z_alpha=1.644854)
  for lim in [0, 1, 2] {
    let cfg : SolverConfig = { ..SolverConfig::default(), max_iters: lim }
    let (sol, cert) = cc.solve_socp_certified(config=cfg)
    assert_eq(sol.status, MaxIterations)
    assert_false(cert.certified_optimal)
  }

  // 3) Simultaneous quadratic objective + SOC (Rocket Guidance) early stop
  let mpc = build_isotropic_thrust_mpc_socp(horizon=4, u_max=1.0)
  let cfg1 : SolverConfig = { ..SolverConfig::default(), max_iters: 1 }
  let (s_mpc, c_mpc) = mpc.solve_socp_certified(config=cfg1)
  assert_eq(s_mpc.status, MaxIterations)
  assert_false(c_mpc.certified_optimal)

  // 4) MISOCP early stop must not report Optimal
  let misocp = build_vol_capped_cardinality_misocp(max_assets=3, vol_cap=0.105)
  let s_misocp = misocp.solve(config=cfg1)
  assert_true(s_misocp.status != Optimal)
}

///|
test "presolve inequality-fixed, activity-fixed, and zero-RHS cones recover certified duals" {
  // 1) Inequality-fixed variable: w in [0, 0.5] with w <= 0
  let m_ineq = Model::new(Maximize)
  let w = m_ineq.add_continuous_var("w", lb=0.0, ub=0.5, obj=1.0)
  let x = m_ineq.add_continuous_var("x", lb=0.0, ub=1.0, obj=2.0)
  m_ineq.add_constraint("fix_w", [{ var_id: w, coeff: 1.0 }], Le, 0.0)
  m_ineq.add_soc_constraint("cap_x", [LinearExpr::from_var(x)], LinearExpr::zero().add_const(0.5))
  let (s1, c1) = m_ineq.solve_socp_certified()
  assert_eq(s1.status, Optimal)
  assert_approx(s1.objective, 1.0, 1.0e-6)
  assert_true(c1.certified_optimal)

  // 2) Multi-variable activity fixing: z1 + z2 <= 0 with z1, z2 >= 0
  let m_act = Model::new(Maximize)
  let z1 = m_act.add_continuous_var("z1", lb=0.0, ub=1.0, obj=2.0)
  let z2 = m_act.add_continuous_var("z2", lb=0.0, ub=1.0, obj=5.0)
  let xa = m_act.add_continuous_var("x", lb=0.0, ub=2.0, obj=1.0)
  m_act.add_constraint("sum_zero", [{ var_id: z1, coeff: 1.0 }, { var_id: z2, coeff: 1.0 }], Le, 0.0)
  m_act.add_soc_constraint("cap_xa", [LinearExpr::from_var(xa)], LinearExpr::zero().add_const(1.0))
  let (s2, c2) = m_act.solve_socp_certified()
  assert_eq(s2.status, Optimal)
  assert_approx(s2.objective, 1.0, 1.0e-6)
  assert_true(c2.certified_optimal)

  // 3) Zero-RHS cone elimination: ||(ux, uy)||_2 <= 0 with quadratic obj + active cone
  let m_zc = Model::new(Minimize)
  let ux = m_zc.add_continuous_var("ux", lb=-1.0, ub=1.0, obj=1.0)
  let uy = m_zc.add_continuous_var("uy", lb=-1.0, ub=1.0, obj=-2.0)
  let xz = m_zc.add_continuous_var("x", lb=-2.0, ub=2.0, obj=1.0)
  m_zc.add_quad_obj_term(ux, ux, 0.5)
  m_zc.add_quad_obj_term(uy, uy, 0.5)
  m_zc.add_soc_constraint(
    "zero_cone",
    [LinearExpr::from_var(ux), LinearExpr::from_var(uy)],
    LinearExpr::zero(),
  )
  m_zc.add_soc_constraint("unit_x", [LinearExpr::from_var(xz)], LinearExpr::zero().add_const(1.0))
  let (s3, c3) = m_zc.solve_socp_certified()
  assert_eq(s3.status, Optimal)
  assert_approx(s3.primal[0], 0.0, 1.0e-6)
  assert_approx(s3.primal[1], 0.0, 1.0e-6)
  assert_approx(s3.primal[2], -1.0, 1.0e-6)
  assert_approx(s3.objective, -1.0, 1.0e-6)
  assert_true(c3.certified_optimal)
}
