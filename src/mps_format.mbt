///|
/// Industry-standard MPS (.mps) format parser (compatible with Netlib LP & MIPLIB).
/// Supports NAME, ROWS (N/L/G/E), COLUMNS (including 'MARKER' 'INTORG'/'INTEND'),
/// RHS, BOUNDS (LO/UP/FX/FR/BV/LI/UI/MI/PL), and ENDATA.

///|
priv enum MpsSection {
  None
  ObjSense
  Rows
  Columns
  Rhs
  Ranges
  Bounds
  QuadObj
  QMatrix
}

///|
fn split_whitespace(s : String) -> Array[String] {
  let out : Array[String] = []
  let mut buf = StringBuilder()
  for ch in s {
    if ch == ' ' || ch == '\t' || ch == '\r' {
      let tok = buf.to_string()
      if tok.length() > 0 {
        out.push(tok)
        buf = StringBuilder()
      }
    } else {
      buf.write_char(ch)
    }
  }
  let rem = buf.to_string()
  if rem.length() > 0 {
    out.push(rem)
  }
  out
}

///|
fn is_mps_comment(line : String) -> Bool {
  for ch in line {
    return ch == '*'
  }
  false
}

///|
/// Parse an industry-standard free-format MPS string into a `Model` (default Minimize).
pub fn parse_mps(
  text : String,
  sense~ : Sense = Minimize,
) -> Model raise ParseError {
  let lines = split_lines(text)
  let model = Model::new(sense)
  let mut section : MpsSection = None
  let mut obj_row_name = ""
  let seen_rows : Map[String, Bool] = Map([])
  let row_name_to_idx : Map[String, Int32] = Map([])
  let row_names : Array[String] = []
  let row_rels : Array[Relation] = []
  let row_terms : Array[Array[Term]] = []
  let row_rhs : Array[Double] = []
  let row_range : Array[Double?] = []

  let var_name_to_id : Map[String, VarId] = Map([])
  let mut in_int_block = false
  let mut saw_rows = false

  for li = 0; li < lines.length(); li = li + 1 {
    let raw = lines[li]
    if raw.length() == 0 || is_mps_comment(raw) {
      continue
    }
    let fields = split_whitespace(raw)
    if fields.length() == 0 {
      continue
    }
    let head = to_lower_ascii(fields[0])

    // Free-format data may start in column one and use a keyword as its name.
    if !saw_rows && head == "name" {
      continue
    }
    if fields.length() == 1 && head == "rows" {
      section = Rows
      saw_rows = true
      continue
    }
    if fields.length() == 1 && head == "columns" {
      section = Columns
      continue
    }
    if fields.length() == 1 && head == "rhs" {
      section = Rhs
      continue
    }
    if fields.length() == 1 && head == "ranges" {
      section = Ranges
      continue
    }
    if fields.length() == 1 && head == "bounds" {
      section = Bounds
      continue
    }
    if fields.length() == 1 && (head == "quadobj" || head == "qsection") {
      section = QuadObj
      continue
    }
    if fields.length() == 1 && head == "qmatrix" {
      section = QMatrix
      continue
    }
    if fields.length() <= 2 && head == "objsense" {
      if fields.length() >= 2 {
        let s = to_lower_ascii(fields[1])
        if s == "max" || s == "maximize" {
          model.set_sense(Maximize)
        } else if s == "min" || s == "minimize" {
          model.set_sense(Minimize)
        }
      } else {
        section = ObjSense
      }
      continue
    }
    if fields.length() == 1 && head == "endata" {
      break
    }

    match section {
      None => raise ParseError("MPS content before ROWS section: " + raw)
      ObjSense => {
        if head == "max" || head == "maximize" {
          model.set_sense(Maximize)
        } else if head == "min" || head == "minimize" {
          model.set_sense(Minimize)
        } else {
          raise ParseError("Unknown MPS OBJSENSE value: " + raw)
        }
      }
      Rows => {
        if fields.length() < 2 {
          raise ParseError("Invalid MPS ROWS entry: " + raw)
        }
        let rtype = to_lower_ascii(fields[0])
        let rname = fields[1]
        if seen_rows.get(rname) is Some(_) {
          raise ParseError("Duplicate MPS row name: " + rname)
        }
        seen_rows[rname] = true
        if rtype == "n" {
          if obj_row_name.length() == 0 {
            obj_row_name = rname
          }
        } else {
          let rel = if rtype == "l" {
            Le
          } else if rtype == "g" {
            Ge
          } else if rtype == "e" {
            Eq
          } else {
            raise ParseError("Unknown MPS row type: " + fields[0])
          }
          let ridx = row_names.length()
          row_name_to_idx.set(rname, ridx)
          row_names.push(rname)
          row_rels.push(rel)
          row_terms.push([])
          row_rhs.push(0.0)
          row_range.push(None)
        }
      }
      Columns => {
        // Check for integer block markers: <name> 'MARKER' 'INTORG' / 'INTEND'
        if fields.length() >= 3 && to_lower_ascii(fields[1]) == "'marker'" {
          let mkind = to_lower_ascii(fields[2])
          if mkind == "'intorg'" {
            in_int_block = true
          } else if mkind == "'intend'" {
            in_int_block = false
          }
          continue
        }
        if fields.length() < 3 {
          raise ParseError("Invalid MPS COLUMNS entry: " + raw)
        }
        let vname = fields[0]
        let vid = match var_name_to_id.get(vname) {
          Some(id) => id
          None => {
            let kind : VarKind = if in_int_block { Integer } else { Continuous }
            let id = model.add_var(vname, kind~)
            var_name_to_id.set(vname, id)
            id
          }
        }
        let mut p = 1
        while p + 1 < fields.length() {
          let rname = fields[p]
          let coeff = match try_parse_double(fields[p + 1]) {
            Some(v) => v
            None =>
              raise ParseError("Invalid MPS coefficient: " + fields[p + 1])
          }
          if rname == obj_row_name {
            let old = model.vars[vid.index]
            model.vars[vid.index] = { ..old, obj: old.obj + coeff, }
          } else {
            match row_name_to_idx.get(rname) {
              Some(ridx) => row_terms[ridx].push({ var_id: vid, coeff, })
              None => ()
            }
          }
          p = p + 2
        }
      }
      Rhs => {
        if fields.length() < 3 {
          raise ParseError("Invalid MPS RHS entry: " + raw)
        }
        let mut p = 1
        while p + 1 < fields.length() {
          let rname = fields[p]
          let val = match try_parse_double(fields[p + 1]) {
            Some(v) => v
            None => raise ParseError("Invalid MPS RHS number: " + fields[p + 1])
          }
          if rname == obj_row_name {
            model.set_obj_constant(-val)
          } else {
            match row_name_to_idx.get(rname) {
              Some(ridx) => row_rhs[ridx] = val
              None => ()
            }
          }
          p = p + 2
        }
      }
      Ranges => {
        if fields.length() < 3 {
          raise ParseError("Invalid MPS RANGES entry: " + raw)
        }
        let mut p = 1
        while p + 1 < fields.length() {
          let rname = fields[p]
          let val = match try_parse_double(fields[p + 1]) {
            Some(v) => v
            None =>
              raise ParseError("Invalid MPS RANGES number: " + fields[p + 1])
          }
          match row_name_to_idx.get(rname) {
            Some(ridx) => row_range[ridx] = Some(val)
            None => ()
          }
          p = p + 2
        }
      }
      Bounds => {
        if fields.length() < 3 {
          raise ParseError("Invalid MPS BOUNDS entry: " + raw)
        }
        let btype = to_lower_ascii(fields[0])
        let vname = fields[2]
        let vid = match var_name_to_id.get(vname) {
          Some(id) => id
          None => {
            let id = model.add_continuous_var(vname)
            var_name_to_id.set(vname, id)
            id
          }
        }
        let old = model.vars[vid.index]
        if btype == "fr" {
          model.set_var_bounds(vid, -1.0e300, 1.0e300)
        } else if btype == "mi" {
          model.set_var_bounds(vid, -1.0e300, old.ub)
        } else if btype == "pl" {
          model.set_var_bounds(vid, old.lb, 1.0e300)
        } else if btype == "bv" {
          model.vars[vid.index] = { ..old, lb: 0.0, ub: 1.0, kind: Binary, }
        } else {
          if fields.length() < 4 {
            raise ParseError("Missing bound value in MPS BOUNDS: " + raw)
          }
          let bval = match try_parse_double(fields[3]) {
            Some(v) => v
            None => raise ParseError("Invalid MPS bound value: " + fields[3])
          }
          if btype == "lo" {
            model.set_var_bounds(vid, bval, old.ub)
          } else if btype == "up" {
            model.set_var_bounds(vid, old.lb, bval)
          } else if btype == "fx" {
            model.set_var_bounds(vid, bval, bval)
          } else if btype == "li" {
            model.vars[vid.index] = { ..old, lb: bval, kind: Integer, }
          } else if btype == "ui" {
            model.vars[vid.index] = { ..old, ub: bval, kind: Integer, }
          } else {
            raise ParseError("Unknown MPS bound type: " + fields[0])
          }
        }
      }
      QuadObj | QMatrix => {
        if fields.length() < 3 {
          raise ParseError("Invalid MPS QUADOBJ/QMATRIX entry: " + raw)
        }
        let v1_name = fields[0]
        let v2_name = fields[1]
        let qval = match try_parse_double(fields[2]) {
          Some(v) => v
          None => raise ParseError("Invalid MPS quadratic value: " + fields[2])
        }
        let v1 = match var_name_to_id.get(v1_name) {
          Some(id) => id
          None => {
            let id = model.add_continuous_var(v1_name)
            var_name_to_id.set(v1_name, id)
            id
          }
        }
        let v2 = match var_name_to_id.get(v2_name) {
          Some(id) => id
          None => {
            let id = model.add_continuous_var(v2_name)
            var_name_to_id.set(v2_name, id)
            id
          }
        }
        match section {
          QuadObj =>
            // Single-triangle QUADOBJ stores symmetric Q in 0.5 * x^T Q x:
            // diagonal (i == j) contributes 0.5 * qval * x_i^2,
            // off-diagonal (i != j) contributes qval * x_i * x_j.
            if v1.index == v2.index {
              model.add_quad_obj_term(v1, v2, 0.5 * qval)
            } else {
              model.add_quad_obj_term(v1, v2, qval)
            }
          QMatrix =>
            // Full-symmetric QMATRIX lists both (i,j) and (j,i), each contributing 0.5 * qval.
            model.add_quad_obj_term(v1, v2, 0.5 * qval)
          _ => ()
        }
      }
    }
  }

  if !saw_rows {
    raise ParseError("MPS input missing ROWS section")
  }

  for i = 0; i < row_names.length(); i = i + 1 {
    match row_range[i] {
      None =>
        model.add_constraint(row_names[i], row_terms[i], row_rels[i], row_rhs[i])
      Some(rval) => {
        let abs_r = rval.abs()
        match row_rels[i] {
          Ge => {
            // b <= a^T x <= b + |r|
            model.add_constraint(row_names[i], row_terms[i], Ge, row_rhs[i])
            model.add_constraint(
              row_names[i] + "_ub",
              row_terms[i],
              Le,
              row_rhs[i] + abs_r,
            )
          }
          Le => {
            // b - |r| <= a^T x <= b
            model.add_constraint(row_names[i], row_terms[i], Le, row_rhs[i])
            model.add_constraint(
              row_names[i] + "_lb",
              row_terms[i],
              Ge,
              row_rhs[i] - abs_r,
            )
          }
          Eq =>
            if rval >= 0.0 {
              model.add_constraint(row_names[i], row_terms[i], Ge, row_rhs[i])
              model.add_constraint(
                row_names[i] + "_ub",
                row_terms[i],
                Le,
                row_rhs[i] + rval,
              )
            } else {
              model.add_constraint(
                row_names[i] + "_lb",
                row_terms[i],
                Ge,
                row_rhs[i] + rval,
              )
              model.add_constraint(row_names[i], row_terms[i], Le, row_rhs[i])
            }
        }
      }
    }
  }
  model
}

///|
/// Export a Model (LP/MILP/QP/MIQP) to industry-standard free-format MPS/QPS text.
/// Returns `Err(...)` instead of silently dropping constraints if SOC/QCP constraints are present.
/// Also returns `Err` when two variables have the same name.
pub fn Model::to_mps_string_checked(
  self : Model,
  name~ : String = "MOONLP",
) -> Result[String, String] {
  if self.has_soc_constraints() {
    return Err(
      "Cannot losslessly export Second-Order Cone or quadratic constraints to MPS/QPS format (only linear constraints and QUADOBJ quadratic objectives are supported)",
    )
  }
  if self.duplicate_variable_name() is Some(duplicate) {
    return Err("Duplicate variable name: " + duplicate)
  }
  let buf = StringBuilder()
  buf.write_string("NAME          ")
  buf.write_string(name)
  match self.sense {
    Minimize => buf.write_string("\nOBJSENSE\n MIN\nROWS\n")
    Maximize => buf.write_string("\nOBJSENSE\n MAX\nROWS\n")
  }
  let used : Map[String, Bool] = Map([])
  for c in self.constraints {
    if c.name != "" {
      if used.get(c.name) is Some(_) {
        return Err("Duplicate MPS constraint name: " + c.name)
      }
      used[c.name] = true
    }
  }
  let mut objective_row = "OBJ"
  let mut suffix = 0
  while used.get(objective_row) is Some(_) {
    suffix = suffix + 1
    objective_row = "OBJ" + suffix.to_string()
  }
  buf.write_string(" N  " + objective_row + "\n")

  let row_names : Array[String] = []
  for i = 0; i < self.constraints.length(); i = i + 1 {
    let c = self.constraints[i]
    let mut rname = c.name
    if rname == "" {
      let base = "R" + i.to_string()
      rname = base
      let mut suffix = 0
      while used.get(rname) is Some(_) {
        suffix = suffix + 1
        rname = base + "_" + suffix.to_string()
      }
      used[rname] = true
    }
    row_names.push(rname)
    let rtype = match c.relation {
      Le => " L  "
      Ge => " G  "
      Eq => " E  "
    }
    buf.write_string(rtype)
    buf.write_string(rname)
    buf.write_string("\n")
  }

  // Build column-major entries: for each variable j, list of (row_name, coeff)
  let col_entries : Array[Array[(String, Double)]] = []
  for j = 0; j < self.vars.length(); j = j + 1 {
    let entries : Array[(String, Double)] = []
    if self.vars[j].obj != 0.0 {
      entries.push((objective_row, self.vars[j].obj))
    }
    col_entries.push(entries)
  }
  for i = 0; i < self.constraints.length(); i = i + 1 {
    let c = self.constraints[i]
    let rname = row_names[i]
    for k = 0; k < c.terms.length(); k = k + 1 {
      let t = c.terms[k]
      if t.coeff != 0.0 {
        col_entries[t.var_id.index].push((rname, t.coeff))
      }
    }
  }

  buf.write_string("COLUMNS\n")
  let mut in_int = false
  let mut mark_id = 0
  for j = 0; j < self.vars.length(); j = j + 1 {
    let v = self.vars[j]
    let need_int = match v.kind {
      Continuous => false
      Integer | Binary => true
    }
    if need_int && !in_int {
      buf.write_string("    MARK")
      buf.write_string(mark_id.to_string())
      buf.write_string("     'MARKER'                 'INTORG'\n")
      mark_id = mark_id + 1
      in_int = true
    } else if !need_int && in_int {
      buf.write_string("    MARK")
      buf.write_string(mark_id.to_string())
      buf.write_string("     'MARKER'                 'INTEND'\n")
      mark_id = mark_id + 1
      in_int = false
    }
    let entries = col_entries[j]
    if entries.length() == 0 {
      buf.write_string("    ")
      buf.write_string(v.name)
      buf.write_string("  " + objective_row + "  0.0\n")
    } else {
      for e = 0; e < entries.length(); e = e + 1 {
        let (rname, coeff) = entries[e]
        buf.write_string("    ")
        buf.write_string(v.name)
        buf.write_string("  ")
        buf.write_string(rname)
        buf.write_string("  ")
        buf.write_string(coeff.to_string())
        buf.write_string("\n")
      }
    }
  }
  if in_int {
    buf.write_string("    MARK")
    buf.write_string(mark_id.to_string())
    buf.write_string("     'MARKER'                 'INTEND'\n")
  }

  buf.write_string("RHS\n")
  if self.obj_constant != 0.0 {
    buf.write_string("    RHS1  " + objective_row + "  ")
    buf.write_string((-self.obj_constant).to_string())
    buf.write_string("\n")
  }
  for i = 0; i < self.constraints.length(); i = i + 1 {
    if self.constraints[i].rhs != 0.0 {
      buf.write_string("    RHS1  ")
      buf.write_string(row_names[i])
      buf.write_string("  ")
      buf.write_string(self.constraints[i].rhs.to_string())
      buf.write_string("\n")
    }
  }

  buf.write_string("BOUNDS\n")
  for j = 0; j < self.vars.length(); j = j + 1 {
    let v = self.vars[j]
    let has_lb = v.lb > -1.0e200
    let has_ub = v.ub < 1.0e200
    match v.kind {
      Binary => {
        buf.write_string(" BV BND1  ")
        buf.write_string(v.name)
        buf.write_string("\n")
        if has_lb && has_ub && v.lb == v.ub {
          buf.write_string(" FX BND1  ")
          buf.write_string(v.name)
          buf.write_string("  ")
          buf.write_string(v.lb.to_string())
          buf.write_string("\n")
        } else {
          if has_lb && v.lb > 0.0 {
            buf.write_string(" LO BND1  ")
            buf.write_string(v.name)
            buf.write_string("  ")
            buf.write_string(v.lb.to_string())
            buf.write_string("\n")
          }
          if has_ub && v.ub < 1.0 {
            buf.write_string(" UP BND1  ")
            buf.write_string(v.name)
            buf.write_string("  ")
            buf.write_string(v.ub.to_string())
            buf.write_string("\n")
          }
        }
      }
      _ =>
        if !has_lb && !has_ub {
          buf.write_string(" FR BND1  ")
          buf.write_string(v.name)
          buf.write_string("\n")
        } else if has_lb && has_ub && v.lb == v.ub {
          buf.write_string(" FX BND1  ")
          buf.write_string(v.name)
          buf.write_string("  ")
          buf.write_string(v.lb.to_string())
          buf.write_string("\n")
        } else {
          if !has_lb {
            buf.write_string(" MI BND1  ")
            buf.write_string(v.name)
            buf.write_string("\n")
          } else if v.lb != 0.0 {
            buf.write_string(" LO BND1  ")
            buf.write_string(v.name)
            buf.write_string("  ")
            buf.write_string(v.lb.to_string())
            buf.write_string("\n")
          }
          if has_ub {
            buf.write_string(" UP BND1  ")
            buf.write_string(v.name)
            buf.write_string("  ")
            buf.write_string(v.ub.to_string())
            buf.write_string("\n")
          }
        }
    }
  }

  if self.has_quad_obj() {
    buf.write_string("QUADOBJ\n")
    let q = self.build_symmetric_hessian()
    let n = self.vars.length()
    for i = 0; i < n; i = i + 1 {
      for j = i; j < n; j = j + 1 {
        if q[i][j] != 0.0 {
          buf.write_string("    ")
          buf.write_string(self.vars[i].name)
          buf.write_string("  ")
          buf.write_string(self.vars[j].name)
          buf.write_string("  ")
          buf.write_string(q[i][j].to_string())
          buf.write_string("\n")
        }
      }
    }
  }

  buf.write_string("ENDATA\n")
  Ok(buf.to_string())
}

///|
/// Export a Model (LP/MILP/QP/MIQP) to industry-standard free-format MPS/QPS text.
/// Aborts instead of silently dropping constraints if SOC/QCP constraints are present;
/// use `to_mps_string_checked()` for non-panicking `Result` error handling.
pub fn Model::to_mps_string(self : Model, name~ : String = "MOONLP") -> String {
  match self.to_mps_string_checked(name~) {
    Ok(s) => s
    Err(msg) => abort(msg)
  }
}
