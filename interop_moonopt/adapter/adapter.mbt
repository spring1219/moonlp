///|
/// Directly convert a `Freon793/moonopt/model.Model` into a `spring1219/moonlp.Model`
/// so any existing `moonopt` linear model can be extended with quadratic objectives,
/// convex quadratic constraints (QCQP), or Second-Order Cone constraints (SOCP/MISOCP).
pub fn from_moonopt(src : @mopt_model.Model) -> @moonlp.Model {
  let sense : @moonlp.Sense = match src.sense() {
    Minimize => Minimize
    Maximize => Maximize
  }
  let dst = @moonlp.Model::new(sense)
  let ids : Array[@moonlp.VarId] = []
  let obj_map = Array::make(src.num_vars(), 0.0)
  let obj_terms = src.objective()
  for k = 0; k < obj_terms.length(); k = k + 1 {
    let (idx, coeff) = obj_terms[k]
    obj_map[idx] = obj_map[idx] + coeff
  }
  for j = 0; j < src.num_vars(); j = j + 1 {
    let v = src.get_var(j)
    let lb = if v.lb <= -@mopt_model.infinite_bound {
      -1.0e300
    } else {
      v.lb
    }
    let ub = if v.ub >= @mopt_model.infinite_bound {
      1.0e300
    } else {
      v.ub
    }
    let kind : @moonlp.VarKind = if v.is_int {
      if lb == 0.0 && ub == 1.0 { Binary } else { Integer }
    } else {
      Continuous
    }
    ids.push(dst.add_var(v.name, lb~, ub~, kind~, obj=obj_map[j]))
  }
  for i = 0; i < src.num_constraints(); i = i + 1 {
    let c = src.constraint(i)
    let terms : Array[@moonlp.Term] = []
    for k = 0; k < c.terms.length(); k = k + 1 {
      let (idx, coeff) = c.terms[k]
      terms.push({ var_id: ids[idx], coeff, })
    }
    let rel : @moonlp.Relation = match c.rel {
      LessEqual => Le
      GreaterEqual => Ge
      Equal => Eq
    }
    dst.add_constraint(c.name, terms, rel, c.rhs)
  }
  dst
}

///|
/// moonopt 0.6.0's MPS writer omits bounds starting at 1e29, while
/// its model represents infinity with 1e30. Reject that interval and duplicate
/// variable names, which would merge independent columns on import.
pub fn write_mps_checked(src : @mopt_model.Model) -> Result[String, String] {
  let seen : Map[String, Bool] = Map([])
  for j = 0; j < src.num_vars(); j = j + 1 {
    let v = src.get_var(j)
    if seen.get(v.name) is Some(_) {
      return Err("Duplicate variable name: " + v.name)
    }
    seen[v.name] = true
    if (v.lb <= -1.0e29 && v.lb > -@mopt_model.infinite_bound) ||
      (v.ub >= 1.0e29 && v.ub < @mopt_model.infinite_bound) {
      return Err("moonopt MPS cannot preserve the finite bound on " + v.name)
    }
  }
  Ok(@mopt_format.write_mps(src))
}
