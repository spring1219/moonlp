"""Exercise the two release ZIPs from clean consumer workspaces outside the source tree."""
import argparse
import json
import re
import stat
import subprocess
import tempfile
from pathlib import Path, PurePosixPath
from zipfile import BadZipFile, ZipFile

if __package__:
    from .verify_packages import check_package
else:
    from verify_packages import check_package


CORE = "spring1219/moonlp"
INTEROP = "spring1219/moonlp_interop"
UPSTREAM = "Freon793/moonopt@0.6.0"
TARGETS = ("native", "js", "wasm-gc")

CORE_MAIN = """\
///|
fn main {
  let model = @moonlp.Model::new(Maximize)
  let x = model.add_continuous_var("x", lb=-2.0, ub=2.0, obj=3.0)
  let y = model.add_continuous_var("y", lb=-2.0, ub=2.0, obj=4.0)
  model.add_soc_constraint(
    "unit_disk",
    [@moonlp.LinearExpr::from_var(x), @moonlp.LinearExpr::from_var(y)],
    @moonlp.LinearExpr::zero().add_const(1.0),
  )
  let (solution, cones) = model.solve_socp_with_duals()
  guard solution.status == @moonlp.Optimal && (solution.objective - 5.0).abs() <= 1.0e-6 &&
    model.verify_socp_certificate(solution, cones).certified_optimal else {
    println("Core consumer failed to verify the optimum of the unit disk")
    @env.exit(1)
  }
  let changed = { ..solution, primal: [2.0, 0.0], objective: 6.0 }
  if model.verify_socp_certificate(changed, cones).certified_optimal {
    println("Core consumer accepted a modified witness")
    @env.exit(1)
  }
  let scaled = @moonlp.Model::new(Maximize)
  let v = scaled.add_continuous_var("v", ub=3.0, obj=1.0)
  scaled.add_constraint("active_cap", [{ var_id: v, coeff: 1.0e-9 }], Le, 1.0e-9)
  scaled.add_soc_constraint(
    "wide_cone", [@moonlp.LinearExpr::from_var(v)], @moonlp.LinearExpr::zero().add_const(2.0),
  )
  let (scaled_solution, scaled_cones) = scaled.solve_socp_with_duals()
  guard scaled_solution.status == @moonlp.Optimal &&
    (scaled_solution.objective - 1.0).abs() <= 1.0e-6 &&
    (scaled_solution.dual[0] * 1.0e-9 - 1.0).abs() <= 1.0e-6 &&
    scaled.verify_socp_certificate(scaled_solution, scaled_cones).certified_optimal else {
    println("Core consumer failed to verify the original-unit multiplier of the scaled constraint")
    @env.exit(1)
  }
  println("core: disk objective=5; scaled objective=1; both witnesses verified")
  let qp = @moonlp.Model::new(Minimize)
  let q = qp.add_continuous_var("q", ub=2.0, obj=-6.0)
  qp.add_constraint("cap", [{ var_id: q, coeff: 1.0e-9 }], Le, 1.0e-9)
  qp.add_quad_obj_term(q, q, 1.0)
  let qp_solution = qp.solve()
  guard qp_solution.status == @moonlp.Optimal && (qp_solution.objective + 5.0).abs() <= 1.0e-8 &&
    (qp_solution.dual[0] * 1.0e-9 + 4.0).abs() <= 1.0e-7 &&
    qp.certify_qp_solution(qp_solution).certified_optimal &&
    !qp.certify_lp_solution(qp_solution).certified_optimal else {
    println("Core consumer failed to verify the scaled QP and certificate scope")
    @env.exit(1)
  }
  qp.set_var_bounds(q, 2.0, 2.0)
  if qp.solve().status != @moonlp.Infeasible {
    println("Core consumer accepted an infeasible fixed-variable QP")
    @env.exit(1)
  }
  println("core: scaled QP objective=-5; original-row multiplier verified; infeasible model rejected")
}
"""

INTEROP_MAIN = """\
///|
fn main {
  let source = @mopt_model.Model::new(Maximize)
  let x = source.add_var("x", ub=3.0)
  source.set_objective([(x, 2.0)])
  source.add_constraint([(x, 1.0)], LessEqual, 2.0)
  let converted = @adapter.from_moonopt(source)
  let linear = converted.solve()
  guard linear.status == @moonlp.Optimal && (linear.objective - 4.0).abs() <= 1.0e-6 else {
    println("Adapter consumer failed the linear conversion")
    @env.exit(1)
  }
  guard @adapter.write_mps_checked(source) is Ok(mps) else {
    println("Adapter consumer failed to export MPS")
    @env.exit(1)
  }
  let handoff = @moonlp.parse_mps(mps, sense=Maximize) catch {
    _ => { println("Core consumer failed to parse the adapter MPS output"); @env.exit(1) }
  }
  let decoded = handoff.solve()
  guard decoded.status == @moonlp.Optimal && (decoded.objective - linear.objective).abs() <= 1.0e-6 else {
    println("Adapter consumer failed the MPS round trip")
    @env.exit(1)
  }
  let converted_x : @moonlp.VarId = { index: x }
  converted.add_soc_constraint(
    "smaller_limit",
    [@moonlp.LinearExpr::from_var(converted_x)],
    @moonlp.LinearExpr::zero().add_const(1.0),
  )
  let (conic, certificate) = converted.solve_socp_certified()
  guard conic.status == @moonlp.Optimal && (conic.objective - 2.0).abs() <= 1.0e-6 &&
    certificate.certified_optimal else {
    println("Adapter consumer failed to certify the conic extension")
    @env.exit(1)
  }
  println("interop: linear=4; MPS round trip passed; conic=2; certificate passed")
}
"""


def package_version(path, expected_module, required_dependencies=()):
    module = check_package(path)
    if module != expected_module:
        raise ValueError(f"Expected {expected_module} in {path}, found {module}")
    with ZipFile(path) as archive:
        manifest = archive.read("moon.mod").decode()
    version = re.search(r'(?m)^version\s*=\s*"([0-9A-Za-z.+-]+)"', manifest)
    if version is None:
        raise ValueError(f"Missing package version in {path}")
    for dependency in required_dependencies:
        pattern = rf'(?m)^[ \t]*"{re.escape(dependency)}"[ \t]*,?[ \t]*(?://[^\n]*)?$'
        if re.search(pattern, manifest) is None:
            raise ValueError(f"Expected dependency {dependency} in {path}")
    return version[1]


def unpack_package(path, destination):
    with ZipFile(path) as archive:
        names = set()
        for entry in archive.infolist():
            relative = PurePosixPath(entry.filename)
            if (
                not relative.parts or relative.is_absolute() or ".." in relative.parts
                or "\\" in entry.filename or ":" in entry.filename
                or relative in names or stat.S_ISLNK(entry.external_attr >> 16)
            ):
                raise ValueError(f"Unsupported ZIP entry in {path}: {entry.filename}")
            names.add(relative)
        archive.extractall(destination)


def write_workspace(root, core_zip, core_version, interop_zip=None, interop_version=None):
    core = root / "core-package"
    unpack_package(core_zip, core)
    nested = core / "interop_moonopt"
    if nested.exists():
        nested.rename(root.parent / f"{root.name}-excluded-interop")

    members = ["core-package", "consumer"]
    deps = [f"{CORE}@{core_version}"]
    packages = [f'"{CORE}"', '"moonbitlang/core/env"']
    program = CORE_MAIN
    if interop_zip is not None:
        unpack_package(interop_zip, root / "interop-package")
        members.append("interop-package")
        deps.extend((f"{INTEROP}@{interop_version}", UPSTREAM))
        packages.extend((f'"{INTEROP}/adapter" @adapter', '"Freon793/moonopt/model" @mopt_model'))
        program = INTEROP_MAIN

    (root / "moon.work").write_text(f"members = {json.dumps(members)}\n", encoding="utf-8")
    consumer = root / "consumer"
    consumer.mkdir()
    dependencies = "\n".join(f'  "{dep}",' for dep in deps)
    (consumer / "moon.mod").write_text(
        'name = "local/release_consumer"\nversion = "0.0.1"\n'
        + f"import {{\n{dependencies}\n}}\n",
        encoding="utf-8",
    )
    imports = "\n".join(f"  {package}," for package in packages)
    (consumer / "moon.pkg").write_text(f'import {{\n{imports}\n}}\n\npkgtype(kind: "executable")\n', encoding="utf-8")
    (consumer / "main.mbt").write_text(program, encoding="utf-8")


def run_consumer(root, target):
    subprocess.run(["moon", "run", "consumer", "--deny-warn", "--target", target], cwd=root, check=True)


def prove_source_paths(root, relative_paths):
    expected = {(root / relative).resolve() for relative in relative_paths}
    actual = set()
    maps = (root / "_build/js/debug/build/local/release_consumer").glob("*.js.map")
    for source_map in maps:
        sources = json.loads(source_map.read_text(encoding="utf-8"))["sources"]
        actual.update(Path(name).resolve() for name in sources)
    if not expected.issubset(actual):
        raise ValueError(f"Consumer source map did not resolve the expected ZIP sources: {relative_paths}")
    print(f"Consumer JS source map resolved: {', '.join(relative_paths)}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("core_zip", type=Path)
    parser.add_argument("interop_zip", type=Path)
    parser.add_argument("--target", action="append", choices=TARGETS, help="Repeat for multiple targets (default: all)")
    args = parser.parse_args()
    try:
        core_version = package_version(args.core_zip, CORE)
        interop_version = package_version(args.interop_zip, INTEROP, (UPSTREAM, f"{CORE}@{core_version}"))
        print(f"Release inputs: {CORE}@{core_version}, {INTEROP}@{interop_version}", flush=True)
        subprocess.run(["moon", "version"], check=True)
        print(f"Upstream: {UPSTREAM} from the MoonBit registry or its local package cache", flush=True)
        with tempfile.TemporaryDirectory(prefix="moonlp-consumer-") as temp:
            workspace = Path(temp).resolve()
            if workspace.is_relative_to(Path(__file__).resolve().parents[1]):
                raise ValueError("Temporary workspace must be outside the source tree")
            core = workspace / "core-workspace"
            interop = workspace / "interop-workspace"
            write_workspace(core, args.core_zip, core_version)
            write_workspace(interop, args.core_zip, core_version, args.interop_zip, interop_version)
            for target in args.target or TARGETS:
                print(f"[{target}] Standalone core and interop consumers", flush=True)
                run_consumer(core, target)
                run_consumer(interop, target)
            if "js" in (args.target or TARGETS):
                prove_source_paths(core, ("core-package/src/socp.mbt",))
                prove_source_paths(interop, ("core-package/src/socp.mbt", "interop-package/adapter/adapter.mbt"))
    except (BadZipFile, KeyError, OSError, ValueError, subprocess.CalledProcessError) as error:
        parser.exit(1, f"Package consumer check failed: {error}\n")


if __name__ == "__main__":
    main()
