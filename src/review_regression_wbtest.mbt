///|
test "tiny LP objective preserves bounded gains and unbounded directions" {
  let width = 17592186044416.0
  let c = 1.0 / width
  let box = Model::new(Maximize)
  let _ = box.add_continuous_var("x", obj=c, ub=width)
  let _ = box.add_continuous_var("y", obj=1.0, ub=1.0)
  let best = box.solve()
  assert_eq(best.status, Optimal)
  assert_eq(best.objective, 2.0)
  assert_true(box.certify_lp_solution(best).certified_optimal)
  for sign in [1.0, -1.0] {
    let ray = Model::new(if sign > 0.0 { Maximize } else { Minimize })
    let _ = ray.add_continuous_var("x", obj=sign * c)
    assert_eq(ray.solve().status, Unbounded)
    let fake = {
      ..best,
      primal: [0.0],
      dual: [],
      reduced_costs: [sign * c],
      objective: 0.0,
    }
    assert_false(ray.certify_lp_solution(fake).certified_optimal)
  }
}

///|
test "dual entry handles scaled rows and tiny prices" {
  let m = Model::new(Minimize)
  let x = m.add_continuous_var("x", obj=1.0)
  m.add_constraint("demand", [{ var_id: x, coeff: 1.0e-14, }], Ge, 1.0)
  let r = solve_lp_dual(m)
  assert_eq(r.status, Optimal)
  assert_approx(r.objective / 1.0e14, 1.0, 1.0e-10)
  assert_true(m.certify_lp_solution(r).certified_optimal)
  let tiny = Model::new(Minimize)
  let a = tiny.add_continuous_var("a", obj=1.0e-16)
  let b = tiny.add_continuous_var("b", obj=1.0e-18)
  tiny.add_constraint(
    "choose",
    [{ var_id: a, coeff: 2.0, }, { var_id: b, coeff: 1.0, }],
    Ge,
    1.0,
  )
  for sol in [solve_lp(tiny), solve_lp_dual(tiny)] {
    assert_eq(sol.status, Optimal)
    assert_approx(sol.objective / 1.0e-18, 1.0, 1.0e-10)
    assert_true(tiny.certify_lp_solution(sol).certified_optimal)
  }
}

///|
test "near-zero cut bound retains incumbent and respects remaining nodes" {
  let m = Model::new(Maximize)
  let x = m.add_binary_var("x", obj=1.0)
  m.add_constraint("half", [{ var_id: x, coeff: 2.0, }], Le, 1.0)
  for budget in [1, 2, 24] {
    let cfg = { ..SolverConfig::default(), max_nodes: budget, }
    let (s, stats) = solve_milp_branch_and_cut(m, config=cfg)
    assert_true(stats.cuts_added > 0)
    assert_eq(s.nodes_explored, stats.nodes_explored)
    assert_true(s.nodes_explored <= budget)
    assert_eq(s.iterations, stats.total_pivots)
    assert_eq(s.primal, [0.0])
    assert_eq(s.objective, 0.0)
    if budget == 24 {
      assert_eq(s.status, Optimal)
      assert_eq(s.mip_gap, 0.0)
    } else {
      assert_true(s.status == Optimal || s.status == NodeLimit)
    }
  }
}

///|
test "MPS section keywords survive as column and vector names" {
  for
    name in [
      "NAME", "OBJSENSE", "ROWS", "COLUMNS", "RHS", "RANGES", "BOUNDS", "ENDATA",
    ] {
    let m = Model::new(Maximize)
    let _ = m.add_continuous_var(name, ub=5.0, obj=1.0)
    let parsed = parse_mps(m.to_mps_string())
    assert_eq(parsed.vars.length(), 1)
    assert_eq(parsed.vars[0].name, name)
    assert_eq(parsed.solve().objective, 5.0)
  }
  let model = parse_mps(
    "NAME P\nOBJSENSE MAX\nROWS\n N OBJ\n L CAP\nCOLUMNS\nX OBJ 1 CAP 1\nRHS\nRHS CAP 5\nENDATA\n",
  )
  assert_eq(model.solve().objective, 5.0)
}

///|
test "MPS objective names preserve constraints, constants, and empty columns" {
  let m = Model::new(Maximize)
  let x = m.add_continuous_var("x", ub=3.0, obj=1.0)
  let _ = m.add_continuous_var("unused", ub=1.0)
  m.set_obj_constant(7.0)
  for name in ["OBJ", "OBJ1", "", "R2", "R2_1"] {
    m.add_constraint(name, [{ var_id: x, coeff: 1.0 }], Le, 1.0)
  }
  let encoded = m.to_mps_string()
  let decoded = parse_mps(encoded)
  assert_eq(decoded.num_vars(), 2)
  assert_eq(decoded.num_constraints(), 5)
  let sol = decoded.solve()
  assert_true(m.verify_solution(sol))
  assert_eq(sol.primal[0], 1.0)
  assert_eq(sol.objective, 8.0)
  m.add_constraint("OBJ", [], Le, 0.0)
  assert_true(m.to_mps_string_checked() is Err(_))
  let ambiguous = "NAME P\nROWS\n N OBJ\n L OBJ\nENDATA\n"
  let rejected = try { let _ = parse_mps(ambiguous); false } catch { _ => true }
  assert_true(rejected)
}

///|
test "scaled LP retains the original bound and distinguishes unbounded rays" {
  for unit in [1.0e-40, 1.0e-20, 1.0e-9, 1.0] {
    let m = Model::new(Maximize)
    let x = m.add_continuous_var("x", obj=1.0)
    m.add_constraint("cap", [{ var_id: x, coeff: unit }], Le, unit)
    let (sol, _) = m.solve_scaled()
    assert_eq(sol.status, Optimal)
    assert_approx(sol.objective, 1.0, 1.0e-8)
    assert_approx(sol.dual[0] * unit, 1.0, 1.0e-8)
    assert_true(m.certify_lp_solution(sol).certified_optimal)
    let y = m.add_continuous_var("y", obj=1.0)
    m.add_constraint("ray", [{ var_id: y, coeff: unit }], Ge, unit)
    let (ray, _) = m.solve_scaled()
    assert_eq(ray.status, Unbounded)
  }
}

///|
test "scaled entry preserves quadratic objectives, cones and integer domains" {
  let m = Model::new(Minimize)
  let x = m.add_continuous_var("x", ub=3.0, obj=-6.0)
  m.add_constraint("cap", [{ var_id: x, coeff: 1.0 }], Le, 1.0)
  m.add_quad_obj_term(x, x, 1.0)
  let (scaled, report) = m.ruiz_scale()
  assert_true(scaled.has_quad_obj())
  assert_eq(report.passes, 0)
  let (q, _) = m.solve_scaled()
  assert_approx(q.objective, -5.0, 1.0e-7)
  assert_true(m.certify_qp_solution(q).certified_optimal)

  let cone = Model::new(Maximize)
  let y = cone.add_continuous_var("y", ub=3.0, obj=1.0)
  cone.add_constraint("outer", [{ var_id: y, coeff: 2.0 }], Le, 4.0)
  cone.add_soc_constraint("inner", [LinearExpr::from_var(y)], LinearExpr::zero().add_const(0.5))
  let (cs, _) = cone.ruiz_scale()
  assert_eq(cs.num_soc_constraints(), 1)
  let (s, _) = cone.solve_scaled()
  assert_true(cone.verify_solution(s))
  assert_approx(s.objective, 0.5, 1.0e-6)
  let b = cone.add_binary_var("b", obj=3.0)
  cone.add_constraint("half", [{ var_id: b, coeff: 1.0 }], Le, 0.5)
  let (mixed, _) = cone.solve_scaled()
  assert_true(cone.verify_solution(mixed))
  assert_approx(mixed.objective, 0.5, 1.0e-6)
}

///|
test "QP presolve restores original multipliers with cross terms in either sense" {
  for sense in [Minimize, Maximize] {
    let sign = if sense == Minimize { 1.0 } else { -1.0 }
    for unit in [1.0e-40, 1.0, 1.0e9] {
      let m = Model::new(sense)
      let x = m.add_continuous_var("x", ub=3.0, obj=-6.0 * sign)
      let y = m.add_continuous_var("y", ub=3.0)
      m.add_quad_obj_term(x, x, sign)
      m.add_quad_obj_term(x, y, sign)
      m.add_quad_obj_term(y, y, sign)
      m.add_constraint("loose", [{ var_id: x, coeff: 1.0 }, { var_id: y, coeff: 1.0 }], Le, 4.0)
      m.add_constraint("cap", [{ var_id: x, coeff: unit }], Le, unit)
      m.add_constraint("fix", [{ var_id: y, coeff: -unit }], Eq, -unit)
      let sol = m.solve_presolved()
      assert_eq(sol.status, Optimal)
      assert_approx(sol.objective, -3.0 * sign, 1.0e-7)
      assert_eq(sol.dual.length(), 3)
      assert_approx(sol.dual[0], 0.0, 1.0e-7)
      assert_approx(sol.dual[1] * unit, -3.0 * sign, 1.0e-7)
      assert_approx(sol.dual[2] * unit, -3.0 * sign, 1.0e-7)
      assert_true(m.certify_qp_solution(sol).certified_optimal)
    }
  }
}

///|
test "checked LP and MPS exports reject duplicate variable names" {
  let model = Model::new(Maximize)
  let _ = model.add_continuous_var("x", ub=1.0, obj=1.0)
  let _ = model.add_continuous_var("x", ub=2.0, obj=10.0)
  let sol = model.solve()
  assert_eq(sol.status, Optimal)
  assert_eq(sol.objective, 21.0)
  assert_eq(model.to_lp_string_checked(), Err("Duplicate variable name: x"))
  assert_eq(model.to_mps_string_checked(), Err("Duplicate variable name: x"))
}

///|
test "checked LP and MPS exports preserve distinct variables on round trip" {
  let model = Model::new(Maximize)
  let _ = model.add_continuous_var("x", ub=1.0, obj=1.0)
  let _ = model.add_continuous_var("y", ub=2.0, obj=10.0)
  guard model.to_lp_string_checked() is Ok(lp) else { fail("LP export failed") }
  guard model.to_mps_string_checked() is Ok(mps) else { fail("MPS export failed") }
  for parsed in [parse_lp(lp), parse_mps(mps)] {
    let sol = parsed.solve()
    assert_eq(parsed.num_vars(), 2)
    assert_eq(sol.status, Optimal)
    assert_eq(sol.objective, 21.0)
  }
}
