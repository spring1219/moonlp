///|
#cfg(target="js")
fn bench_arguments() -> ArrayView[String] {
  match @env.args() {
    [_, _, .. arguments] => arguments
    _ => []
  }
}

///|
#cfg(not(target="js"))
fn bench_arguments() -> ArrayView[String] {
  match @env.args() {
    [_, .. arguments] => arguments
    [] => []
  }
}

///|
fn ring_model(size : Int, quadratic : Bool) -> @moonlp.Model {
  let model = @moonlp.Model::new(if quadratic { Minimize } else { Maximize })
  let vars = Array::makei(size, i => {
    let name = "load" + i.to_string()
    if quadratic {
      let x = model.add_continuous_var(name, lb=-1.0e300)
      model.add_quad_obj_term(x, x, 1.0)
      x
    } else {
      model.add_continuous_var(name, obj=1.0)
    }
  })
  // Summing the rows bounds the sum. In the QP, Cauchy-Schwarz then
  // gives sum(x_i^2) >= size. Both optima are attained by x_i = 1.
  for i in 0..<size {
    model.add_constraint(
      "station" + i.to_string(),
      [{ var_id: vars[i], coeff: 2.0 }, { var_id: vars[(i + 1) % size], coeff: 1.0 }],
      if quadratic { Ge } else { Le },
      3.0,
    )
  }
  model
}

///|
fn disk_model(size : Int) -> @moonlp.Model {
  let model = @moonlp.Model::new(Maximize)
  for i in 0..<size {
    let label = i.to_string()
    let x = model.add_continuous_var("x" + label, lb=-1.0e300, obj=3.0)
    let y = model.add_continuous_var("y" + label, lb=-1.0e300, obj=4.0)
    model.add_soc_constraint(
      "disk" + label,
      [@moonlp.LinearExpr::from_var(x), @moonlp.LinearExpr::from_var(y)],
      @moonlp.LinearExpr::zero().add_const(1.0),
    )
  }
  model
}

///|
fn main {
  let (mode, size_text) = match bench_arguments() {
    [size] => ("lp", size)
    ["--mode", ("qp" | "socp") as mode, size] => (mode, size)
    _ => ("", "")
  }
  let size = match (mode, size_text) {
    ("socp", "16") => 16
    (("lp" | "qp" | "socp"), "32") => 32
    (("lp" | "qp" | "socp"), "64") => 64
    (("lp" | "qp"), "128") => 128
    _ => {
      println("Usage: scale_bench <32|64|128> | --mode qp <32|64|128> | --mode socp <16|32|64>")
      @env.exit(2)
    }
  }
  let (model, expected, repeats) = match mode {
    "qp" => (ring_model(size, true), size.to_double(), 5)
    "socp" => (disk_model(size), 5.0 * size.to_double(), 5)
    _ => (ring_model(size, false), size.to_double(), 20)
  }
  let start = @env.now()
  for _trial in 0..<repeats {
    let sol = model.solve()
    if sol.status != Optimal || !sol.objective.is_finite() ||
      (sol.objective - expected).abs() > 1.0e-5 {
      abort("invalid solution")
    }
  }
  let elapsed = @env.now() - start
  if mode == "lp" {
    println("size=\{size} nnz=\{2 * size} solves=20 elapsed_ms=\{elapsed}")
  } else {
    println("mode=\{mode} size=\{size} vars=\{model.num_vars()} solves=\{repeats} elapsed_ms=\{elapsed}")
  }
}
