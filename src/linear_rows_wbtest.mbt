///|
test "LP and QP row scaling preserves the optimum and original multipliers" {
  for scale in [1.0e-9, 1.0, 1.0e9] {
    for relation in [Le, Ge, Eq] {
      let model = Model::new(Minimize)
      let x = model.add_continuous_var("x", lb=-1.0e300, obj=-4.0)
      let sign = if relation == Ge { -1.0 } else { 1.0 }
      let coeff = sign * scale
      model.add_constraint("active", [{ var_id: x, coeff }], relation, coeff)
      let lp = model.solve()
      assert_eq(lp.status, Optimal)
      assert_approx(lp.objective, -4.0, 1.0e-7)
      assert_approx(lp.primal[0], 1.0, 1.0e-7)
      assert_approx(lp.dual[0] * coeff, -4.0, 1.0e-7)
      assert_true(model.certify_lp_solution(lp).certified_optimal)
      assert_true(model.verify_socp_certificate(lp, []).certified_optimal)
      model.add_quad_obj_term(x, x, 1.0)
      let qp = model.solve()
      assert_eq(qp.status, Optimal)
      assert_approx(qp.objective, -3.0, 1.0e-7)
      assert_approx(qp.primal[0], 1.0, 1.0e-7)
      assert_approx(qp.dual[0] * coeff, -2.0, 1.0e-7)
      assert_true(model.certify_qp_solution(qp).certified_optimal)
      assert_true(model.verify_socp_certificate(qp, []).certified_optimal)
    }
  }
}

///|
test "uniformly scaled fixed and constant rows cannot hide infeasibility" {
  for scale in [1.0e-9, 1.0, 1.0e9] {
    let model = Model::new(Minimize)
    let x = model.add_continuous_var("x", lb=2.0, ub=2.0)
    model.add_constraint("cap", [{ var_id: x, coeff: scale }], Le, scale)
    let witness = { ..Solution::empty(Optimal, 0, 1), primal: [2.0], dual: [0.0] }
    assert_eq(model.solve().status, Infeasible)
    assert_eq(solve_lp_dual(model).status, Infeasible)
    assert_eq(model.solve_presolved().status, Infeasible)
    assert_false(model.verify_solution(witness))
    assert_false(model.certify_lp_solution(witness).certified_optimal)
    model.add_quad_obj_term(x, x, 1.0)
    assert_eq(model.solve().status, Infeasible)
    assert_false(model.certify_qp_solution({ ..witness, objective: 4.0 }).certified_optimal)
  }
  let cancelled = Model::new(Minimize)
  let x = cancelled.add_continuous_var("x")
  let terms = [{ var_id: x, coeff: 2.0 }, { var_id: x, coeff: -2.0 }]
  cancelled.add_constraint("contradiction", terms, Le, -1.0e-9)
  let witness = { ..Solution::empty(Optimal, 0, 1), primal: [0.0], dual: [0.0] }
  assert_eq(cancelled.solve().status, Infeasible)
  assert_false(cancelled.certify_lp_solution(witness).certified_optimal)
  cancelled.add_quad_obj_term(x, x, 1.0)
  assert_eq(cancelled.solve().status, Infeasible)
  assert_false(cancelled.certify_qp_solution(witness).certified_optimal)
}

///|
test "scaled certificates reject wrong-sign cancellation and invalid arithmetic" {
  let model = Model::new(Minimize)
  let x = model.add_continuous_var("x", obj=1.0)
  model.add_constraint("cap", [{ var_id: x, coeff: 1.0e9 }], Le, 1.0e9)
  let wrong_sign = {
    ..Solution::empty(Optimal, 0, 1),
    primal: [1.0],
    dual: [1.0e-9],
    objective: 1.0,
  }
  let lp = model.solve()
  assert_false(model.certify_lp_solution(wrong_sign).dual_feasible)
  let inf = 1.0 / 0.0
  let nan = 0.0 / 0.0
  for tol in [0.0, -1.0, inf, nan] {
    assert_false(model.certify_lp_solution(lp, tol~).certified_optimal)
    assert_eq(model.solve(config={ ..SolverConfig::default(), tol }).status, NumericalError)
  }
  assert_false(model.certify_lp_solution({ ..lp, dual: [1.0e308] }).certified_optimal)
  model.add_quad_obj_term(x, x, 1.0)
  let qp = model.solve()
  let bad_qp = { ..wrong_sign, dual: [3.0e-9], objective: 2.0 }
  assert_false(model.certify_qp_solution(bad_qp).dual_feasible)
  for tol in [0.0, -1.0, inf, nan] {
    assert_false(model.certify_qp_solution(qp, tol~).certified_optimal)
    assert_eq(model.solve(config={ ..SolverConfig::default(), tol }).status, NumericalError)
  }
  assert_false(model.certify_qp_solution({ ..qp, dual: [1.0e308] }).certified_optimal)
  model.set_var_bounds(x, nan, 2.0)
  assert_eq(model.solve().status, NumericalError)
  assert_false(model.certify_qp_solution(qp).certified_optimal)
}

///|
test "certificates reject unsupported model types and branch-and-bound keeps its relaxation" {
  let witness = { ..Solution::empty(Optimal, 0, 1), primal: [2.0], dual: [] }
  let cone = Model::new(Minimize)
  let x = cone.add_continuous_var("x", ub=3.0)
  cone.add_soc_constraint("unit", [LinearExpr::from_var(x)], LinearExpr::zero().add_const(1.0))
  assert_false(cone.certify_lp_solution(witness).certified_optimal)
  assert_false(cone.certify_qp_solution(witness).certified_optimal)
  assert_false(cone.verify_socp_certificate(witness, [[0.0, 0.0]]).certified_optimal)
  assert_true(cone.verify_socp_certificate({ ..witness, primal: [0.5] }, [[0.0, 0.0]]).certified_optimal)

  let binary = Model::new(Maximize)
  let b = binary.add_binary_var("b", obj=1.0)
  binary.add_constraint("cap", [{ var_id: b, coeff: 1.0e-9 }], Le, 0.5e-9)
  let relaxation = solve_lp(binary)
  assert_eq(relaxation.status, Optimal)
  assert_approx(relaxation.objective, 0.5, 1.0e-8)
  assert_false(binary.certify_lp_solution(relaxation).certified_optimal)
  assert_false(binary.certify_qp_solution(relaxation).certified_optimal)
  assert_false(binary.verify_socp_certificate(relaxation, []).certified_optimal)
  let integer = binary.solve()
  assert_eq(integer.status, Optimal)
  assert_approx(integer.objective, 0.0, 1.0e-8)
  binary.add_quad_obj_term(b, b, -0.25)
  let qp_relaxation = solve_qp(binary)
  assert_eq(qp_relaxation.status, Optimal)
  assert_approx(qp_relaxation.primal[0], 0.5, 1.0e-8)
  let miqp = binary.solve()
  assert_eq(miqp.status, Optimal)
  assert_approx(miqp.objective, 0.0, 1.0e-8)
  binary.add_soc_constraint("unit", [LinearExpr::from_var(b)], LinearExpr::zero().add_const(1.0))
  let (soc_relaxation, cones) = binary.solve_socp_with_duals()
  assert_eq(soc_relaxation.status, Optimal)
  assert_approx(soc_relaxation.primal[0], 0.5, 1.0e-7)
  assert_false(binary.verify_socp_certificate(soc_relaxation, cones).certified_optimal)
  let misocp = binary.solve()
  assert_eq(misocp.status, Optimal)
  assert_approx(misocp.objective, 0.0, 1.0e-8)

  let quadratic = Model::new(Minimize)
  let q = quadratic.add_continuous_var("q", ub=3.0)
  quadratic.add_quad_obj_term(q, q, 1.0)
  assert_false(quadratic.certify_lp_solution(witness).certified_optimal)
  assert_true(quadratic.certify_qp_solution(quadratic.solve()).certified_optimal)
}

///|
test "bounded QP keeps its active-row optimum at each scale" {
  for scale in [1.0e-9, 1.0, 1.0e9] {
    let model = Model::new(Minimize)
    let x = model.add_continuous_var("x", ub=2.0, obj=-6.0)
    model.add_quad_obj_term(x, x, 1.0)
    model.add_constraint("cap", [{ var_id: x, coeff: scale }], Le, scale)
    let sol = model.solve()
    assert_eq(sol.status, Optimal)
    assert_approx(sol.objective, -5.0, 1.0e-8)
    assert_approx(sol.dual[0] * scale, -4.0, 1.0e-7)
    assert_true(model.certify_qp_solution(sol).certified_optimal)
  }
}
