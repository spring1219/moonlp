///|
/// Combine duplicate columns before determining the scale of a linear row.
fn normalized_linear_row(
  row : Constraint,
  num_vars : Int32,
  for_simplex~ : Bool = false,
) -> (Constraint, Double)? {
  if !is_finite_double(row.rhs) { return None }
  let positions : Map[Int32, Int32] = Map([])
  let combined : Array[Term] = []
  for term in row.terms {
    let index = term.var_id.index
    if index < 0 || index >= num_vars || !is_finite_double(term.coeff) { return None }
    match positions.get(index) {
      Some(position) => {
        let coeff = combined[position].coeff + term.coeff
        if !is_finite_double(coeff) { return None }
        combined[position] = { ..term, coeff }
      }
      None => {
        positions[index] = combined.length()
        combined.push(term)
      }
    }
  }
  let mut scale = 0.0
  for term in combined {
    scale = @cmp.maximum(scale, term.coeff.abs())
  }
  if scale == 0.0 {
    scale = if row.rhs == 0.0 { 1.0 } else { row.rhs.abs() }
  } else if for_simplex {
    // Avoid shrinking order-one columns of a mixed-scale row below the
    // pivot threshold. Ruiz equilibration handles the remaining disparity.
    let mut smallest = scale
    for term in combined {
      if term.coeff != 0.0 {
        smallest = @cmp.minimum(smallest, term.coeff.abs())
      }
    }
    scale = @cmp.minimum(scale, @cmp.maximum(1.0, smallest))
    // Use a power of two to retain the stored coefficient ratios.
    let bits = scale.reinterpret_as_uint64()
    let exponent = bits & 0x7ff0_0000_0000_0000UL
    scale = if exponent == 0UL {
      (1UL << (63 - bits.clz())).reinterpret_as_double()
    } else {
      exponent.reinterpret_as_double()
    }
  }

  let terms : Array[Term] = []
  for term in combined {
    if term.coeff != 0.0 {
      let coeff = term.coeff / scale
      if coeff == 0.0 { return None }
      terms.push({ ..term, coeff })
    }
  }
  let rhs = row.rhs / scale
  if !is_finite_double(rhs) || (row.rhs != 0.0 && rhs == 0.0) { return None }
  Some(({ ..row, terms, rhs }, scale))
}

///|
fn normalize_linear_rows(model : Model, for_simplex~ : Bool = false) -> (Model, Array[Double])? {
  let rows : Array[Constraint] = []
  let scales : Array[Double] = []
  for row in model.constraints {
    guard normalized_linear_row(row, model.vars.length(), for_simplex~) is Some((normalized, scale)) else {
      return None
    }
    rows.push(normalized)
    scales.push(scale)
  }
  Some(({ ..model, constraints: rows }, scales))
}

///|
/// The solver's multipliers are for rows divided by their scales.
fn restore_linear_duals(sol : Solution, scales : Array[Double]) -> Solution {
  if sol.status != Optimal {
    return sol
  }
  if sol.dual.length() != scales.length() {
    return Solution::empty(NumericalError, sol.iterations, sol.nodes_explored)
  }
  let dual : Array[Double] = []
  for i in 0..<sol.dual.length() {
    let original = sol.dual[i] / scales[i]
    if !is_finite_double(original) || (original == 0.0 && sol.dual[i] != 0.0) {
      return Solution::empty(NumericalError, sol.iterations, sol.nodes_explored)
    }
    dual.push(original)
  }
  { ..sol, dual }
}
