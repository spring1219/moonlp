///|
fn main {
  let args = @env.args()
  let level = args.last().unwrap_or("5")
  let z = match level {
    "1" => 2.326347874040841
    "5" => 1.6448536269514722
    "10" => 1.2815515655446004
    _ => { println("Usage: risk_demo <1|5|10> (allowed exceedance percent)"); @env.exit(2) }
  }
  let m = @moonlp.build_chance_constrained_socp(z_alpha=z)
  let (sol, duals) = m.solve_socp_with_duals()
  let cert = m.verify_socp_certificate(sol, duals)
  if !cert.certified_optimal { abort("uncertified solution") }
  let x = sol.primal
  let variance = 0.25*x[0]*x[0] + 0.64*x[1]*x[1] + 0.16*x[2]*x[2]
  let residual = 2.0*x[0] + 3.0*x[1] + 1.5*x[2] + z*variance.sqrt() - 100.0
  println("risk_percent,x1,x2,x3,profit,capacity_residual,duality_gap")
  println("\{level},\{x[0]},\{x[1]},\{x[2]},\{sol.objective},\{residual},\{cert.duality_gap}")
}
