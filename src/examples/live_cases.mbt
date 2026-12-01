///|
fn print_live_solution(
  name : String,
  model : @moonlp.Model,
  fields : Array[(String, Int32, Int32, Int32)],
) -> Unit {
  let solution = model.solve()
  guard solution.status == @moonlp.Optimal else {
    println("\{name} solve failed: \{@debug.to_string(solution.status)}")
    @env.exit(1)
  }
  let primal = solution.primal
  guard primal.length() == model.num_vars() &&
    primal.all(value => value.is_finite()) &&
    solution.objective.is_finite() else {
    println("\{name} solve produced an invalid decision vector or objective")
    @env.exit(1)
  }

  let result : Map[String, Json] = {
    "status": Json::string("Optimal"),
    "objective": Json::number(solution.objective),
  }
  for (field, start, count, stride) in fields {
    let values = Array::makei(count, i => {
      Json::number(primal[start + i * stride])
    })
    result[field] = Json::array(values)
  }
  println(Json::object(result).stringify())
}

///|
fn run_live_optimization_case(name : String) -> Bool {
  // Each field specifies its first primal index, count, and stride. The MPC
  // builders store states before controls and interleave the two thrust axes.
  match name {
    "markowitz-qp" =>
      print_live_solution(name, @moonlp.build_markowitz_portfolio_qp(), [
        ("weights", 0, 6, 1),
      ])
    "cardinality-miqp" =>
      print_live_solution(name, @moonlp.build_cardinality_portfolio_miqp(), [
        ("weights", 0, 6, 1),
        ("selected", 6, 6, 1),
      ])
    "vol-capped-misocp" =>
      print_live_solution(name, @moonlp.build_vol_capped_cardinality_misocp(), [
        ("weights", 0, 6, 1),
        ("selected", 6, 6, 1),
      ])
    "unit-commitment" =>
      print_live_solution(name, @moonlp.build_unit_commitment_miqp(), [
        ("dispatch", 0, 5, 1),
        ("on", 5, 5, 1),
      ])
    "sparse-ridge" =>
      print_live_solution(name, @moonlp.build_best_subset_ridge_miqp(), [
        ("beta", 0, 5, 1),
        ("selected", 5, 5, 1),
      ])
    "chance-constrained" =>
      print_live_solution(name, @moonlp.build_chance_constrained_socp(), [
        ("x", 0, 3, 1),
      ])
    "rocket-socp" =>
      print_live_solution(name, @moonlp.build_isotropic_thrust_mpc_socp(), [
        ("ux", 16, 4, 2),
        ("uy", 17, 4, 2),
      ])
    "rocket-misocp" =>
      print_live_solution(name, @moonlp.build_switched_isotropic_mpc_misocp(), [
        ("ux", 16, 4, 2),
        ("uy", 17, 4, 2),
        ("burn", 24, 4, 1),
      ])
    "linear-mpc" =>
      print_live_solution(name, @moonlp.build_linear_mpc_qp(), [("u", 16, 8, 1)])
    "svm-dual" =>
      print_live_solution(name, @moonlp.build_svm_dual_qp(), [
        ("alpha", 0, 8, 1),
      ])
    "hybrid-mpc" =>
      print_live_solution(name, @moonlp.build_hybrid_mpc_miqp(), [
        ("u", 10, 5, 1),
        ("fire", 15, 5, 1),
      ])
    _ => return false
  }
  true
}
