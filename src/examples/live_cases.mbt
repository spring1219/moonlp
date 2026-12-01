///|
fn print_live_solution(
  name : String,
  model : @moonlp.Model,
  fields : Array[(String, Int32)],
) -> Unit {
  let solution = model.solve()
  guard solution.status == @moonlp.Optimal else {
    println("\{name} solve failed: \{@debug.to_string(solution.status)}")
    @env.exit(1)
  }
  let mut expected = 0
  for (_, size) in fields { expected = expected + size }
  let primal = solution.primal
  guard primal.length() == expected && primal.all(value => value.is_finite()) &&
    solution.objective.is_finite() else {
    println("\{name} solve produced an invalid decision vector or objective")
    @env.exit(1)
  }

  let result : Map[String, Json] = {
    "status": Json::string("Optimal"),
    "objective": Json::number(solution.objective),
  }
  let mut offset = 0
  for (field, size) in fields {
    let next = offset + size
    result[field] = Json::array(primal[offset:next].map(value => Json::number(value)))
    offset = next
  }
  println(Json::object(result).stringify())
}

///|
fn run_live_optimization_case(name : String) -> Bool {
  match name {
    "markowitz-qp" =>
      print_live_solution(name, @moonlp.build_markowitz_portfolio_qp(), [("weights", 6)])
    "cardinality-miqp" =>
      print_live_solution(name, @moonlp.build_cardinality_portfolio_miqp(), [("weights", 6), ("selected", 6)])
    "vol-capped-misocp" =>
      print_live_solution(name, @moonlp.build_vol_capped_cardinality_misocp(), [("weights", 6), ("selected", 6)])
    "unit-commitment" =>
      print_live_solution(name, @moonlp.build_unit_commitment_miqp(), [("dispatch", 5), ("on", 5)])
    "sparse-ridge" =>
      print_live_solution(name, @moonlp.build_best_subset_ridge_miqp(), [("beta", 5), ("selected", 5)])
    _ => return false
  }
  true
}
