///|
/// Two workshops share a heat budget. Adding the two resource rows gives
/// 3x + 4y <= 20, attained at x=4, y=2.
pub fn workshop_mps() -> String {
  let data =
  #|NAME WORKSHOP
  #|ROWS
  #| N COST
  #| L HEAT
  #| L FLOOR
  #|COLUMNS
  #| PANEL COST -3 HEAT 2
  #| PANEL FLOOR 1
  #| RAIL COST -4 HEAT 1
  #| RAIL FLOOR 3
  #|RHS
  #| STOCK HEAT 10 FLOOR 10
  #|ENDATA
  data
}

///|
/// Build a 5-city Traveling Salesman Problem (TSP) using Miller-Tucker-Zemlin (MTZ)
/// subtour elimination constraints (20 binary edge vars + 4 continuous order vars).
/// Exact optimal tour length = 80.0 (0 -> 1 -> 3 -> 4 -> 2 -> 0).
pub fn build_tsp5_mtz_model() -> Model {
  let dist = [
    [0.0, 10.0, 15.0, 20.0, 12.0],
    [10.0, 0.0, 35.0, 25.0, 18.0],
    [15.0, 35.0, 0.0, 30.0, 14.0],
    [20.0, 25.0, 30.0, 0.0, 16.0],
    [12.0, 18.0, 14.0, 16.0, 0.0],
  ]
  let n = 5
  let m = Model::new(Minimize)
  let x : Array[Array[VarId]] = []
  for i = 0; i < n; i = i + 1 {
    let row : Array[VarId] = []
    for j = 0; j < n; j = j + 1 {
      if i == j {
        row.push({ index: -1, })
      } else {
        row.push(
          m.add_binary_var(
            "x_" + i.to_string() + "_" + j.to_string(),
            obj=dist[i][j],
          ),
        )
      }
    }
    x.push(row)
  }
  let u : Array[VarId] = [{ index: -1, }]
  for i = 1; i < n; i = i + 1 {
    u.push(m.add_continuous_var("u_" + i.to_string(), lb=1.0, ub=4.0))
  }
  for i = 0; i < n; i = i + 1 {
    let out_terms : Array[Term] = []
    let in_terms : Array[Term] = []
    for j = 0; j < n; j = j + 1 {
      if i != j {
        out_terms.push({ var_id: x[i][j], coeff: 1.0, })
        in_terms.push({ var_id: x[j][i], coeff: 1.0, })
      }
    }
    m.add_constraint("out_" + i.to_string(), out_terms, Eq, 1.0)
    m.add_constraint("in_" + i.to_string(), in_terms, Eq, 1.0)
  }
  for i = 1; i < n; i = i + 1 {
    for j = 1; j < n; j = j + 1 {
      if i != j {
        m.add_constraint(
          "mtz_" + i.to_string() + "_" + j.to_string(),
          [
            { var_id: u[i], coeff: 1.0, },
            { var_id: u[j], coeff: -1.0, },
            { var_id: x[i][j], coeff: 4.0, },
          ],
          Le,
          3.0,
        )
      }
    }
  }
  m
}
