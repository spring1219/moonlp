///|
fn main {
  let size = match @env.args().last() {
    Some("32") => 32
    Some("64") => 64
    Some("128") => 128
    _ => { println("Usage: scale_bench <32|64|128>"); @env.exit(2) }
  }
  let model = @moonlp.Model::new(Maximize)
  let vars = []
  for i = 0; i < size; i = i + 1 {
    vars.push(model.add_continuous_var("load" + i.to_string(), obj=1.0))
  }
  // Summing the ring constraints gives 3*sum(x) <= 3*n, attained at x=1.
  for i = 0; i < size; i = i + 1 {
    model.add_constraint("station" + i.to_string(), [
      {var_id:vars[i], coeff:2.0}, {var_id:vars[(i+1)%size], coeff:1.0}
    ], Le, 3.0)
  }
  let start = @env.now()
  for _trial = 0; _trial < 20; _trial = _trial + 1 {
    let sol = model.solve()
    if sol.status != Optimal || (sol.objective-size.to_double()).abs() > 1.0e-5 { abort("invalid solution") }
  }
  println("size=\{size} nnz=\{2*size} solves=20 elapsed_ms=\{@env.now()-start}")
}
