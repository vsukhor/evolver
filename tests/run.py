#!/usr/bin/env python3
"""Headless regression runner for Surface Evolver. See README.md."""
import argparse, concurrent.futures as cf, fnmatch, itertools, json, math, os, random, re, resource
import shutil, struct, subprocess, sys, tempfile
from pathlib import Path

sys.dont_write_bytecode = True
import commands, datafiles, formulas, surfaces
import methods as quantity_methods

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
FIXTURES = HERE / "fixtures"
SAMPLES = ROOT / "fe"

BASE_FLAGS = ["-std=gnu99", "-w", "-g", "-DLINUX", "-DPTHREADS"]
# The linker turns "add errmsg@gottpoff(%rip),%rax" into an lea, which sets no flags, but gcc
# tests the flags to see if the address is null. So ubsan may report a null errmsg, depending
# on what ran before. With local-exec the linker has nothing to rewrite.
VARIANTS = {  # name: (compile flags, link flags)
    "plain": (["-O2"], []),
    "asan": (["-O1", "-fno-omit-frame-pointer", "-fsanitize=address,undefined",
              "-fsanitize-recover=all", "-ftls-model=local-exec"], ["-fsanitize=address,undefined"]),
    "tsan": (["-O1", "-fsanitize=thread"], ["-fsanitize=thread"]),
    # Fused multiply-adds round differently, so a result that holds only by exact cancellation
    # shows up here.
    "fma": (["-O2", "-march=haswell"], []),
}


# ---------------------------------------------------------------- building

def source_names():
    """The sources CMakeLists.txt builds, with graphics replaced by nulgraph."""
    text = (ROOT / "CMakeLists.txt").read_text()
    m = re.search(r"^set\(sources\s+([^)]*)\)", text, re.M)
    if not m or "glutgraph" not in m.group(1).split():
        sys.exit("cannot find the source list, set(sources ...), in CMakeLists.txt")
    return ["nulgraph" if n == "glutgraph" else n for n in m.group(1).split()]


def build(variant, src, build_root, jobs):
    """Compile src out of tree; only stale objects are rebuilt."""
    cflags, ldflags = VARIANTS[variant]
    out = build_root / variant
    out.mkdir(parents=True, exist_ok=True)
    flags = BASE_FLAGS + cflags
    stamp = out / "config.json"
    config = json.dumps([str(src), flags])
    fresh = stamp.exists() and stamp.read_text() == config

    sources = [src / f"{n}.c" for n in source_names()]
    if not re.search(r"\bset_graphics_title\s*\(", (src / "nulgraph.c").read_text(errors="replace")):
        sources.append(HERE / "nulgraph_stub.c")
    sources.append(HERE / "free_memory_stub.c")
    newest_header = max(h.stat().st_mtime for h in src.glob("*.h"))

    def compile_one(c):
        o = out / f"{c.stem}.o"
        if fresh and o.exists() and o.stat().st_mtime > max(c.stat().st_mtime, newest_header):
            return o, False
        r = subprocess.run(["gcc", *flags, f"-I{src}", "-c", str(c), "-o", str(o)],
                           capture_output=True, text=True)
        if r.returncode:
            sys.exit(f"compile failed: {c}\n{r.stderr}")
        return o, True

    with cf.ThreadPoolExecutor(jobs) as ex:
        done = list(ex.map(compile_one, sources))
    exe = out / "evolver"
    if any(changed for _, changed in done) or not exe.exists():
        r = subprocess.run(["gcc", *ldflags, *[str(o) for o, _ in done], "-o", str(exe),
                            "-lpthread", "-lm"], capture_output=True, text=True)
        if r.returncode:
            sys.exit(f"link failed ({variant})\n{r.stderr}")
    stamp.write_text(config)
    return exe


# ---------------------------------------------------------------- running

class Run:
    def __init__(self, rc, out):
        self.rc, self.out = rc, out          # rc is None on timeout

    @property
    def ended(self):
        """Reached the end of the script without dying or hanging.
        Sanitizer exit codes are ignored; their reports are checked separately."""
        return "@@END" in self.out and self.rc is not None and self.rc >= 0

    def why(self):
        if self.rc is None:
            return "timed out"
        if self.rc < 0:
            return f"killed by signal {-self.rc}"
        return f"exit {self.rc}" + ("" if "@@END" in self.out else ", script did not finish")

    def state(self, label):
        """Parsed '@@ST label ...' line as a list of floats, or None."""
        m = re.search(rf"@@ST {re.escape(label)} (.*)", self.out)
        try:
            return [float(v) for v in m.group(1).split()] if m else None
        except ValueError:
            return None

    def between(self, a, b=None):
        tail = self.out.partition(f"@@{a}\n")[2]
        return tail.partition(f"@@{b}\n")[0] if b else tail


def mark(name):
    return f'printf "@@{name}\\n"\n'


def state(label):
    # Only x and y, so it also works for models in the plane.
    return (f'printf "@@ST {label} %.17g %.17g %.17g %.17g %g\\n",'
            "total_energy,sum(body,volume),sum(vertex,x+2*y),"
            "sum(vertex,x^2+3*y^2+x*y),vertex_count\n")


def energy(label):
    # For surfaces so broken that evaluating body volumes raises another error.
    return f'printf "@@ST {label} %.17g\\n",total_energy\n'


def evolver(exe, model, script, args=(), timeout=60, prepend="", path=None, env=None,
            memory=None):
    """prepend goes before the datafile's own text; path overrides EVOLVERPATH;
    env has further environment variables; memory caps the address space in bytes, for cases
    whose failure is a runaway that could exhaust the machine (not for sanitizer builds, which
    reserve far more address space than they use)."""
    with tempfile.TemporaryDirectory(prefix="evtest_") as tmp:
        (Path(tmp) / Path(model).name).write_bytes(prepend.encode() + Path(model).read_bytes())
        env = dict(os.environ, EVOLVERPATH=path or str(SAMPLES),
                   ASAN_OPTIONS="detect_leaks=0:halt_on_error=0",
                   TSAN_OPTIONS="halt_on_error=0", **(env or {}))
        text = script + mark("END") + "q\nq\n"
        limit = None
        if memory and "san" not in Path(exe).parent.name:
            def limit():
                resource.setrlimit(resource.RLIMIT_AS, (memory, memory))
        p = subprocess.Popen([str(exe), *args, Path(model).name], cwd=tmp, env=env,
                             stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                             stderr=subprocess.STDOUT, preexec_fn=limit)
        try:
            out, _ = p.communicate(text.encode(), timeout=timeout)
            rc = p.returncode
        except subprocess.TimeoutExpired:
            p.kill()
            out, _ = p.communicate()
            rc = None
        return Run(rc, out.decode(errors="replace"))


def diff(a, b):
    """Largest relative difference between two states; inf if not comparable."""
    if a is None or b is None or len(a) != len(b):
        return float("inf")
    worst = 0.0
    for x, y in zip(a, b):
        d = abs(x - y) / max(1.0, abs(x), abs(y))
        worst = max(worst, d if d == d else float("inf"))
    return worst


def close(a, b, tol):
    d = diff(a, b)
    return d <= tol, f"relative difference {d:.3g} (limit {tol:g})"


def same_energy(after, recalc):
    """Compare the energy reported after an error with a fresh calculation."""
    if after is None or recalc is None:
        return False, "energy could not be read"
    return (diff(after[:1], recalc[:1]) <= 1e-8,
            f"reports {after[0]:.10g} after the error, recalc gives {recalc[0]:.10g}")


class Skip(Exception):
    pass


# ---------------------------------------------------------------- recovery suite
#
# Each command fails on the trap after it has moved vertices.
# single_step: evolver promises to put the old coordinates back, so the state
# must match the one before the command. Use False for commands that do not promise this.

LONGJ = "longj\n1 1 1\n0.5\n0.1 0.1 0.1"  # wave vector, phase, amplitude

TRAPPED = [  # name, setup, command, single_step
    ("gradient_step", "", "g 1", True),
    ("gradient_fixed_scale", "m 0.1", "g 1", True),
    ("gradient_conj", "conj_grad on", "g 1", True),
    ("gradient_quadratic", "quadratic", "g 1", True),
    ("gradient_lagrange", "lagrange 2", "g 1", True),
    ("gradient_named_quantities", "convert_to_quantities", "g 1", True),
    ("hessian", "", "hessian", True),
    ("hessian_bunch_kaufman", "bunch_kaufman on", "hessian", True),
    ("hessian_seek", "", "hessian_seek", True),
    ("jiggle", "", "j 0.1", True),
    ("long_jiggle", "", LONGJ, True),
]

# These use results of earlier steps (or of the random number generator), so a
# retry after a failure may rightly differ.
CARRIES_HISTORY = {"gradient_conj", "hessian_seek", "jiggle"}


def prepare(setup, steps):
    return f"r\nr\n{setup}\ng {steps}\n"


def trapped_case(exe, name, setup, command, single_step, args=()):
    model = FIXTURES / "trap_cube.fe"
    # The command has to push some vertex past the current top or bottom.
    for steps, direction in itertools.product((5, 3, 2, 1), (1, -1)):
        r = evolver(exe, model, prepare(setup, steps)
                    + f"dir := {direction}\n" + state("before")
                    + "wall := max(vertex,dir*z)+1e-5\n"
                    + mark("CMD") + command + "\n" + state("after") + mark("CMDEND")
                    + "wall := 1000\nrecalc\n" + state("recalc")
                    + mark("CHECK") + "C\n" + mark("CHECKEND")
                    + command + "\n" + state("retry"), args=args)
        if "ERROR 1264" in r.between("CMD", "CMDEND"):
            break
    else:
        yield "trap_fired", False, "the injected error never happened, so nothing was tested"
        return r
    before, after, recalc = r.state("before"), r.state("after"), r.state("recalc")
    yield "survives", r.ended, r.why()
    yield "energy_consistent", *same_energy(after, recalc)
    check = r.between("CHECK", "CHECKEND").replace("Enter command:", "").strip()
    yield "topology_check", check == "Checks completed.", check[:200] or "no output"
    if single_step:
        ok, d = close(before[2:] if before else None, after[2:] if after else None, 1e-12)
        yield "coords_restored", ok, "vertex positions before vs after the error: " + d
    if single_step and name not in CARRIES_HISTORY:
        clean = evolver(exe, model, prepare(setup, steps) + command + "\n" + state("clean"),
                        args=args)
        ok, d = close(clean.state("clean"), r.state("retry"), 1e-7)
        yield "retry_matches_clean", ok, "same command rerun vs never-failed run: " + d
    return r


def sample_case(exe, model, script, expect_error):
    """An error that occurs naturally in a shipped sample."""
    r = evolver(exe, SAMPLES / model, script + mark("CMD") + "hessian\n" + mark("CMDEND")
                + energy("after") + "recalc\n" + energy("recalc") + "hessian\nhessian\n")
    if f"ERROR {expect_error}" not in r.between("CMD", "CMDEND"):
        yield "error_raised", False, f"expected ERROR {expect_error}; nothing was tested"
        return r
    yield "survives", r.ended, r.why()
    yield "energy_consistent", *same_energy(r.state("after"), r.state("recalc"))
    return r


# hessian keeps its saved coordinates after it succeeds, and V then moves the
# vertices. A later error must not bring those old coordinates back.
CONTEXT_SETUP = "r\ng 3\nhessian\nV\n"


def repeated_failure_case(exe):
    """Recovery must work every time, including when restoring itself fails:
    the wall is already below the surface, so recalc in the recovery fails too."""
    r = evolver(exe, FIXTURES / "trap_cube.fe",
                prepare("", 5) + state("before")
                + ("wall := max(vertex,z)+1e-5\ng 1\nwall := 1000\n") * 4
                + state("after") + "wall := 0\ng 1\nhessian\nrecalc\nwall := 1000\nrecalc\n"
                + state("buried") + "g 1\nhessian\n")
    if r.out.count("ERROR 1264") < 5:
        yield "trap_fired", False, "the injected errors did not happen"
        return r
    yield "survives", r.ended, r.why()
    before = r.state("before")
    for label in ("after", "buried"):
        ok, d = close(before[2:] if before else None,
                      r.state(label)[2:] if r.state(label) else None, 1e-12)
        yield f"coords_restored_{label}", ok, d
    return r


def subshell_case(exe):
    """Inside the hessian_menu subshell, an error must not undo the user's own edits."""
    r = evolver(exe, FIXTURES / "trap_cube.fe",
                prepare("", 5) + "hessian_menu\n1\n=\nV\n" + state("before")
                + mark("CMD") + "print log(-1)\n" + mark("CMDEND") + state("after") + "q\nq\n")
    if "subcommand" not in r.out or "ERROR" not in r.between("CMD", "CMDEND"):
        yield "error_raised", False, "the subshell or its error was not reached"
        return r
    ok, d = close(r.state("before"), r.state("after"), 1e-12)
    yield "state_unchanged", ok, d
    return r


def menu_undo_case(exe):
    """hessian_menu option 7 (undo) must still work after j in its subshell."""
    r = evolver(exe, FIXTURES / "trap_cube.fe",
                prepare("", 5) + state("before") + "hessian_menu\n1\n=\nj 0.1\n"
                + state("jiggled") + "q\n7\nq\n" + state("after"))
    yield "survives", r.ended, r.why()
    if diff(r.state("before"), r.state("jiggled")) < 1e-6:
        yield "jiggled", False, "j did not move anything, so undo was not tested"
        return r
    ok, d = close(r.state("before"), r.state("after"), 1e-12)
    yield "coords_restored", ok, d
    return r


SQUARE_GRAD = {  # name: commands that evaluate the squared gradient, after "r", "g 5"
    "recalc": "squared_gradient on\nrecalc\n",
    "gradient": "squared_gradient on\ng 2\n",
    "hessian": "squared_gradient on\nhessian\n",
    "hessian_seek": "squared_gradient on\nhessian_seek\n",
    "linear_metric": "linear_metric on\nsquared_gradient on\nrecalc\nhessian\nhessian_seek\n",
    "normal_off": "hessian_normal off\nlinear_metric on\nsquared_gradient on\nrecalc\n",
    "menu": "hessian_menu\n1\n2\n3\nG\nS\nq\nrecalc\n",
    # A vertex that is free in all directions has no projection matrix.
    "free_vertex": "set vertex no_hessian_normal where id==9\n"
                   "hessian_menu\n1\n2\n3\nG\nS\nq\nrecalc\n",
    # An error in the menu's subshell drops the metric but keeps the Hessian.
    "after_error": "linear_metric on\nhessian_menu\n1\n=\nprint log(-1)\n"
                   "squared_gradient on\nrecalc\nq\nq\nrecalc\n",
}


SQUARE_GRAD_ERRORS = {"after_error": ["ERROR 1425"]}  # which it causes itself


def square_grad_case(exe, name, script):
    """Squared-gradient mode must work with no Hessian at hand, and switch off cleanly."""
    r = evolver(exe, SAMPLES / "cube.fe",
                "r\ng 5\n" + script + state("on")
                + "squared_gradient off\nrecalc\n" + state("off") + "recalc\n" + state("again"))
    yield "survives", r.ended, r.why()
    on, off = r.state("on"), r.state("off")
    active = on and off and 1e-6 < abs(on[0] - off[0]) < 1e6    # false for nan
    yield "mode_active", bool(active), f"energy {on and on[0]} with the mode on, {off and off[0]} off"
    errors = re.findall(r"ERROR \d+", r.out)
    expected = SQUARE_GRAD_ERRORS.get(name, [])
    yield "only_expected_errors", errors == expected, f"{errors}, expected {expected}"
    yield "energy_consistent", *same_energy(off, r.state("again"))
    return r


# Squared gradient by central differences, less the part along the volume gradient.
SQUARE_GRAD_DIFFERENCES = """hessian_normal off
vertex[1].x := -0.2
recalc
body[1].target := body[1].volume
define vertex attribute dee real[3]
define vertex attribute dvv real[3]
step := 1e-5
nn := 1
eaa := 0
vaa := 0
while nn <= 3 do { foreach vertex vv do { vv.x[nn] += step; recalc; eaa := total_energy; \
vaa := body[1].volume; vv.x[nn] -= 2*step; recalc; vv.dee[nn] := (eaa-total_energy)/2/step; \
vv.dvv[nn] := (vaa-body[1].volume)/2/step; vv.x[nn] += step; }; nn += 1; }
recalc
sff := sum(vertex,dee[1]^2+dee[2]^2+dee[3]^2)
sgg := sum(vertex,dvv[1]^2+dvv[2]^2+dvv[3]^2)
sfg := sum(vertex,dee[1]*dvv[1]+dee[2]*dvv[2]+dee[3]*dvv[3])
printf "@@ST expected %.17g\\n",sff-sfg*sfg/sgg
squared_gradient on
recalc
""".replace("\\\n", "")


def square_grad_value_case(exe):
    """The squared gradient must leave out the part balanced by the volume constraint."""
    r = evolver(exe, SAMPLES / "cube.fe", SQUARE_GRAD_DIFFERENCES + energy("got"))
    yield "survives", r.ended, r.why()
    ok, d = close(r.state("expected"), r.state("got"), 1e-7)
    yield "matches_differences", ok, d
    return r


def square_grad_converges_case(exe, setup):
    """Seeks on the squared gradient must take it to zero, at the energy minimum."""
    r = evolver(exe, SAMPLES / "cube.fe",
                f"r\n{setup}\ng 5\n" + energy("start")
                + "squared_gradient on\n" + "hessian_seek\n" * 5
                + "squared_gradient off\nrecalc\n" + energy("end"))
    yield "survives", r.ended, r.why()
    # As printed by the seeks; total_energy also has the part hessian_normal ignores.
    square = [float(v) for v in re.findall(r"square gradient: (\S+)", r.out)]
    start, end = r.state("start"), r.state("end")
    yield "reaches_zero", len(square) == 5 and 0 <= square[-1] < 1e-12, f"seeks gave {square}"
    yield "energy_not_raised", bool(start and end) and end[0] <= start[0], f"{start} to {end}"
    return r


SQUARE_GRAD_CONVERGES = {  # name: arguments for square_grad_converges_case
    "plain": ("",),
    "sparse_constraints": ("sparse_constraints on",),
    "named_quantities": ("convert_to_quantities",),
    "area_normalization": ("area_normalization on",),
}


SQUARE_GRAD_STEPS = {  # name: (model, setup) for g in squared gradient mode
    "cube": (SAMPLES / "cube.fe", "r\ng 2\n"),
    "named_quantities": (SAMPLES / "cube.fe", "convert_to_quantities\nr\ng 2\n"),
    "sparse_constraints": (SAMPLES / "cube.fe", "r\nsparse_constraints on\ng 2\n"),
    "quadratic": (SAMPLES / "cube.fe", "r\nquadratic\ng 2\n"),
    "constraint": (FIXTURES / "drop_constraint.fe", "r\ng 2\n"),
    "boundary": (FIXTURES / "drop_boundary.fe", "r\ng 2\n"),
    "no_volume": (SAMPLES / "cat.fe", "r\ng 2\n"),
    "pressure": (SAMPLES / "cube.fe", "r\ng 2\nset body[1] pressure 1\n"),
    "full_torus": (SAMPLES / "phelanc.fe", "g 2\n"),  # converts to quantities during g
}


def square_grad_steps_case(exe, model, setup):
    """g must follow the true gradient of the squared gradient, always downhill."""
    on = setup + "squared_gradient on\nrecalc\n"
    changes = []
    for scale in ("1e-5", "1e-6"):
        r = evolver(exe, model, on + f"estimate on\nm {scale}\n" + mark("S") + "g\n" + mark("E"))
        changes.append([float(x) for x in re.findall(r"change *: *(\S+)", r.between("S", "E"))])
    if [len(c) for c in changes] != [2, 2]:
        yield "estimates_made", False, f"{changes}, {re.findall(r'ERROR.*', r.out)[:1]}"
        return r
    # The difference leaves out what the first step does to restore the volume.
    estimated, actual = (a - b for a, b in zip(*changes))
    # On a boundary the pressure depends slightly on the choice of parameters.
    tol = 1e-2 if "boundary" in model.name else 2e-3
    yield "gradient_is_right", abs(estimated - actual) < tol * abs(actual), \
        f"estimated change {estimated:.6g}, actual {actual:.6g}"
    r = evolver(exe, model, on + energy("start") + mark("S") + "g 12\n"
                + mark("E")
                + 'printf "@@ST error %.17g\\n",sum(body,abs(volume-target))\n')
    yield "survives", r.ended, r.why()
    values = [float(x) for x in re.findall(r"energy: *(\S+)", r.between("S", "E"))]
    start = r.state("start")
    yield "goes_down", bool(start) and len(values) == 12 \
        and all(b < a for a, b in zip(start + values, values)), f"{start} then {values}"
    if "pressure" not in setup:
        error = r.state("error")
        yield "volume_kept", bool(error) and error[0] < 1e-4, f"total volume error {error}"
    return r


def square_grad_error_case(exe):
    """An error during g must put the surface back and keep the mode on."""
    r = evolver(exe, FIXTURES / "trap_cube.fe",
                prepare("", 5) + "squared_gradient on\nrecalc\n" + state("before")
                + "wall := max(vertex,z)+1e-6\n" + mark("CMD") + "g 1\n" + mark("CMDEND")
                + "wall := 1000\nrecalc\n" + state("after") + "g 1\n" + state("moved"))
    yield "survives", r.ended, r.why()
    yield "error_raised", "ERROR" in r.between("CMD", "CMDEND"), "no error, so nothing was tested"
    before, after, moved = r.state("before"), r.state("after"), r.state("moved")
    yield "state_restored", *close(before, after, 1e-5)
    yield "later_g_works", bool(after and moved) and moved[0] < after[0], f"{after} to {moved}"
    return r


def square_grad_runge_kutta_case(exe):
    r = evolver(exe, SAMPLES / "cube.fe", "r\ng 2\nsquared_gradient on\nrecalc\nrunge_kutta on\n"
                + "m 0.001\n" + mark("S") + "g 3\n" + mark("E"))
    yield "survives", r.ended, r.why()
    values = [float(x) for x in re.findall(r"energy: *(\S+)", r.between("S", "E"))]
    yield "goes_down", len(values) == 3 and values == sorted(values, reverse=True), str(values)
    return r


def square_grad_boundary_case(exe):
    """The squared gradient must not depend on whether a boundary or a constraint
    holds the contact line."""
    runs = {}
    for kind in ("constraint", "boundary"):
        r = runs[kind] = evolver(exe, FIXTURES / f"drop_{kind}.fe",
                                 "r\nm 0.02\ng 300\nhessian_normal off\nsquared_gradient on\nrecalc\n"
                                 + energy("square"))
        yield "survives", r.ended, f"{kind}: {r.why()}"
    con, bdry = (runs[k].state("square") for k in ("constraint", "boundary"))
    yield "small", bool(con and bdry) and max(con[0], bdry[0]) < 0.01, f"{con} and {bdry}"
    return r


APPROX_CURVATURE = "approximate_curvature\n"    # goes at the top of the datafile
APPROX_SAMPLES = {  # name: (datafile, setup); all have fixed volumes or quantities
    "cube": ("cube.fe", "r"),
    "two_bodies": ("phelanc.fe", "r"),
    "constraints": ("mound.fe", "r"),
    "quantity": ("qmound.fe", "r"),
    "boundaries": ("column.fe", "r"),
    "string": ("twointor.fe", "r"),
    "string_constraint": ("slidestr.fe", "r"),
    "sparse": ("phelanc.fe", "sparse_constraints on\nr"),
}


def approx_curvature_case(exe, model, setup):
    """approximate_curvature must lower the energy and keep the fixed volumes."""
    def volumes(label):
        return (f'printf "@@ST {label} %.17g %.17g\\n",total_energy,'
                "max(body where volfixed,abs(volume-target))\n")
    # The first steps mend the volume, which may raise the energy.
    r = evolver(exe, SAMPLES / model, f"{setup}\ng 10\n" + volumes("start") + "g 40\n"
                + volumes("end"), prepend=APPROX_CURVATURE)
    yield "survives", r.ended, r.why()
    start, end = r.state("start"), r.state("end")
    yield "no_errors", "ERROR" not in r.out, "an error was reported"
    yield "energy_falls", bool(start and end) and end[0] < start[0], f"{start} to {end}"
    yield "volume_kept", bool(end) and end[1] < 1e-5, f"largest volume error {end and end[1]}"
    return r


def approx_curvature_boundary_case(exe):
    """Each step must be the same whether a boundary or a constraint holds the contact
    line. The minimum is close to the one found without approximate_curvature."""
    runs = {}
    for kind in ("constraint", "boundary"):
        r = runs[kind] = evolver(exe, FIXTURES / f"drop_{kind}.fe",
                                 "r\ng 5\n" + state("early") + "g 500\n" + state("late"),
                                 prepend=APPROX_CURVATURE)
        yield "survives", r.ended, f"{kind}: {r.why()}"
    con, bdry = runs["constraint"], runs["boundary"]
    yield "same_steps", *close(con.state("early"), bdry.state("early"), 1e-9)
    late = bdry.state("late")
    yield "minimum", bool(late) and abs(late[0] - 3.880) < 0.005, f"energy {late and late[0]}"
    return r


def approx_curvature_simplex_case(exe):
    """Not implemented for simplex models, which must be said, not computed wrongly."""
    r = evolver(exe, SAMPLES / "simplex3.fe", "g 1\n", prepend=APPROX_CURVATURE)
    yield "survives", r.ended, r.why()
    yield "error_raised", "ERROR 6100" in r.out, "no ERROR 6100"
    return r


def long_jiggle_case(exe):
    """longj must leave the energy up to date, and cancelling it must change nothing."""
    r = evolver(exe, FIXTURES / "trap_cube.fe",
                prepare("", 5) + state("before") + "longj\nx\n" + state("cancelled")
                + LONGJ + "\n" + state("after") + "recalc\n" + state("recalc"))
    yield "survives", r.ended, r.why()
    ok, d = close(r.state("before"), r.state("cancelled"), 0)
    yield "cancel_changes_nothing", ok, d
    if diff(r.state("before"), r.state("after")) < 1e-6:
        yield "moved", False, "longj did not move anything, so nothing was tested"
        return r
    yield "energy_consistent", *same_energy(r.state("after"), r.state("recalc"))
    return r


def context_case(exe, script):
    """An expression error in some context must not disturb later commands."""
    r = evolver(exe, FIXTURES / "trap_cube.fe",
                CONTEXT_SETUP + state("before") + mark("CMD") + script + mark("CMDEND")
                + state("after") + "g 2\n" + state("later"))
    if not re.search(r"ERROR \d+", r.between("CMD", "CMDEND")):
        yield "error_raised", False, "no error was reported; nothing was tested"
        return r
    yield "survives", r.ended, r.why()
    ok, d = close(r.state("before"), r.state("after"), 1e-12)
    yield "state_unchanged", ok, d
    clean = evolver(exe, FIXTURES / "trap_cube.fe", CONTEXT_SETUP + "g 2\n" + state("later"))
    ok, d = close(clean.state("later"), r.state("later"), 1e-12)
    yield "later_commands_match", ok, d
    return r


CONTEXTS = {
    "expression": "print log(-1)\n",
    "redirected_output": 'print log(-1) >> "out.txt"\n',
    "piped_output": 'print log(-1) | "cat"\n',
    "procedure_in_loop": "foo := { foreach vertex vv do { local qq; qq := 1; print log(-qq); } }\n"
                         "foo\nif 1 then { foo; print 7 }\n",
    "function_call": "function real bar(real a) { return log(a); }\nprint bar(-1)\nprint bar(-2)\n",
    "syntax": "g := := 3\nfoo := { print (1+ }\n",
    "missing_element": "print vertex[99999].x\n",
}


STRING_FACET_MODELS = {"linear": "", "quadratic": "quadratic\n", "lagrange": "lagrange 3\n"}


def string_facet_case(exe, setup, args=()):
    """A facet method in the string model must give an error and leave the surface alone."""
    r = evolver(exe, FIXTURES / "string_face.fe",
                f"r\n{setup}recalc\n" + state("before") + mark("CMD")
                + "define quantity probe energy method facet_area global\n"
                + "recalc\ng\nhessian\n" + mark("CMDEND")
                + "set probe info_only\nrecalc\n" + state("after") + "g\n" + state("moved"),
                args=args)
    yield "survives", r.ended, r.why()
    yield "error_raised", "ERROR 5996" in r.between("CMD", "CMDEND"), "no ERROR 5996"
    ok, d = close(r.state("before"), r.state("after"), 1e-12)
    yield "state_unchanged", ok, d
    yield "later_g_works", diff(r.state("after"), r.state("moved")) > 1e-6, "g did not move anything"
    return r


def string_facet_load_case(exe):
    """The same with the quantity in the datafile; a model without faces must still load."""
    quantity = "quantity probe info_only method facet_area global\n"
    ok = evolver(exe, FIXTURES / "quantity_string.fe", state("end"), prepend=quantity)
    yield "no_faces_loads", ok.ended and ok.state("end") is not None, ok.why()
    r = evolver(exe, FIXTURES / "string_face.fe", "", prepend=quantity)
    yield "survives", r.rc == 0, r.why()
    yield "error_raised", "ERROR 5996" in r.out, "no ERROR 5996"
    return r


FULL_GRAVITY_MODELS = {"linear": "", "quadratic": "quadratic\n", "lagrange": "lagrange 2\n"}


def full_gravity_case(exe, setup):
    """full_gravity_method must act just like built-in gravity, so adding it to the
    energy equals doubling the gravitational constant."""
    def run(gravity, quantity, script):
        return evolver(exe, FIXTURES / "quantity_cube.fe", setup + script,
                       prepend=f"gravity_constant {gravity}\n{quantity}")
    quantity = "quantity probe {} method full_gravity_method global\n"
    value = 'printf "@@ST {} %.17g\\n",{}\n'.format
    change = "gravity_constant := {}\n" + "recalc\n"
    r = run(1, quantity.format("info_only"),
            value("on", "probe.value") + value("total_on", "total_energy")
            + change.format(0) + value("off", "probe.value") + value("total_off", "total_energy")
            + change.format(2) + value("double", "probe.value"))
    yield "survives", r.ended, r.why()
    on, total_on, off, total_off, double = (
        (r.state(k) or [float("nan")])[0] for k in ("on", "total_on", "off", "total_off", "double"))
    yield "value", on > 1 and abs(on - (total_on - total_off)) < 1e-9, \
        f"method gives {on:.10g}, built-in gravity {total_on - total_off:.10g}"
    yield "follows_constant", off == 0 and abs(double - 2 * on) < 1e-9, \
        f"{off:.10g} with constant 0, {double:.10g} with 2, {on:.10g} with 1"
    steps = "g 5\nhessian\n" + state("end")
    added = run(0.1, quantity.format("energy"), steps)
    yield "moves_like_gravity", *close(run(0.2, "", steps).state("end"), added.state("end"), 1e-7)
    return r


def stability_ratios(exe, model, script):
    r = evolver(exe, model, script + mark("S") + "stability_test\n" + mark("E")
                + "g 2\nstability_test\n", timeout=20)
    return r, [float(x) for x in re.findall(r"ratio (\S+)", r.between("S", "E"))]


def string_torus_case(exe):
    """A string model with no facet methods of its own must not be refused, even where
    evolver looks at all facets, as it does for body volumes on a torus."""
    r = evolver(exe, SAMPLES / "100grain.fe",
                "convert_to_quantities\nrecalc\ng 2\nhessian\nrecalc\n" + state("end"))
    yield "survives", r.ended, r.why()
    errors = re.findall(r"ERROR.*", r.out)
    yield "no_errors", not errors and r.state("end") is not None, str(errors[:2])
    return r


def crystal_case(exe):
    """crystal.fe must find its Wulff vectors, also where file names are case sensitive."""
    r = evolver(exe, SAMPLES / "crystal.fe", "g 5\n" + state("end"))
    yield "survives", r.ended, r.why()
    errors = re.findall(r"ERROR.*", r.out)
    yield "no_errors", not errors and r.state("end") is not None, str(errors[:2])
    return r


def stress_integral_case(exe):
    """The integrand is a number that picks the stress component, so one that depends on
    coordinates must give an error. The xx, yy and zz components add up to twice the area."""
    def run(integrand, script):
        return evolver(exe, FIXTURES / "quantity_cube.fe", script, prepend=(
            "parameter component = 11\n"
            f"quantity probe info_only method stress_integral global\nscalar_integrand: {integrand}\n"))
    r = run("component", "".join(
        f"component := {c}\nrecalc\n" + f'printf "@@ST {c} %.17g %.17g\\n",probe.value,total_area\n'
        for c in (11, 22, 33)))
    values = [r.state(str(c)) for c in (11, 22, 33)]
    yield "constant_works", r.ended and None not in values and "ERROR" not in r.out, r.why()
    yield "trace", None not in values and abs(
        sum(v[0] for v in values) - 2 * values[0][1]) < 1e-9, str(values)
    for name, integrand in {"coordinate": "x^2+y*x+1", "condition": "11 + (z > 5)",
                            "user_function": "usr1"}.items():
        r = run(integrand, "")
        yield f"{name}_survives", r.rc == 0, r.why()
        yield f"{name}_error", "ERROR 1784" in r.out, "no ERROR 1784"
    return r


def writhe_case(exe, method):
    """These methods use the third coordinate, so they must be refused in the plane."""
    quantity = f"quantity probe info_only method {method} global\n"
    value = 'printf "@@ST end %.17g\\n",probe.value\n'
    space = evolver(exe, FIXTURES / "quantity_string.fe", value, prepend=quantity)
    yield "works_in_space", space.ended and abs((space.state("end") or [0])[0]) > 1e-4, \
        f"{space.why()}, value {space.state('end')}"
    r = evolver(exe, FIXTURES / "plane_string.fe",
                "recalc\n" + state("before") + mark("CMD") + "define " + quantity + "print probe.value\n"
                + mark("CMDEND") + "g\n")
    yield "survives", r.ended, r.why()
    yield "error_raised", "ERROR 6101" in r.between("CMD", "CMDEND"), "no ERROR 6101"
    load = evolver(exe, FIXTURES / "plane_string.fe", "", prepend=quantity)
    yield "load_survives", load.rc == 0, load.why()
    yield "load_error", "ERROR 6101" in load.out, "no ERROR 6101"
    return r


def torsion_angles():
    """(angle, length) for each edge of the curve in quantity_string.fe, torsion_wire.fe
    and torsion_torus.fe: how far the plane of the curve turns at that edge."""
    p = [(0, 0, 0), (1, 0, .3), (1.4, .8, 0), (1, 1.5, .5), (.1, 1.2, .1), (-.4, .6, .4)]
    def cross(a, b):
        return [a[k - 2] * b[k - 1] - a[k - 1] * b[k - 2] for k in range(3)]
    def dot(a, b):
        return sum(x * y for x, y in zip(a, b))
    side = [[b - a for a, b in zip(p[i - 1], p[i])] for i in range(6)]
    for i in range(6):
        a, b, c = side[i - 2], side[i - 1], side[i]
        ab, bc = cross(a, b), cross(b, c)
        yield (math.asin(dot(ab, c) * math.sqrt(dot(b, b) / dot(ab, ab) / dot(bc, bc))),
               math.sqrt(dot(b, b)))


def twist_case(exe, args=()):
    """Splitting straight edges does not change the curve, so it must not change twist."""
    # The edges of quantity_string.fe are already split in four when loaded.
    expected = sum(angle for angle, _ in torsion_angles()) / (2 * math.pi)
    show = 'printf "@@ST {} %.17g %.17g\\n",probe.value,sum(edge,probe)\n'.format
    r = evolver(exe, FIXTURES / "quantity_string.fe",
                show("loaded") + "r\n" + show("refined")
                + "reverse_orientation edge where id%3==0\nrecalc\n" + show("reversed"),
                args=args, prepend="quantity probe info_only method twist global\n")
    yield "survives", r.ended, r.why()
    for label in ("loaded", "refined", "reversed"):
        got = r.state(label)
        yield label, got is not None and max(abs(v - expected) for v in got) < 1e-12, \
            f"{got}, expected {expected:.17g}"
    return r


def sq_torsion_case(exe, fixture, args=()):
    """As for twist. The forces must also be the slope of the energy."""
    expected = sum(angle ** 2 / length for angle, length in torsion_angles())
    show = 'printf "@@ST {} %.17g\\n",probe.value\n'.format
    def run(script, use="info_only"):
        return evolver(exe, FIXTURES / fixture, script, args=args,
                       prepend=f"quantity probe {use} method sq_torsion\n")
    r = run(show("loaded") + "r\n" + show("refined") + "r\n" + show("twice")
            + "reverse_orientation edge where id%3==0\nrecalc\n" + show("reversed"))
    yield "survives", r.ended, r.why()
    for label in ("loaded", "refined", "twice", "reversed"):
        got = r.state(label)
        yield label, got is not None and abs(got[0] - expected) < 1e-9, f"{got}, expected {expected:.12g}"

    # Move the corners a little either way before splitting the edges.
    h = 1e-5
    def moved(step):
        return run(f"foreach vertex vv do {{ vv.x += {step}*sin(3*vv.id); vv.y += {step}*cos(5*vv.id);"
                   f" vv.z += {step}*sin(7*vv.id) }}\nr\nm 0\ng\n" + show("energy")
                   + 'foreach vertex vv do printf "@@F %.17g %.17g %.17g %.17g %.17g %.17g\\n",'
                     "vv.x,vv.y,vv.z,vv.v_force[1],vv.v_force[2],vv.v_force[3]\n", "energy")
    low, mid, high = (moved(s) for s in (-h, 0, h))
    rows = [[[float(v.strip("()")) for v in line.split()] for line in re.findall(r"@@F (.*)", m.out)]
            for m in (low, mid, high)]
    if not all(m.ended and m.state("energy") for m in (low, mid, high)) or not all(rows):
        yield "force", False, "no forces"
    else:
        slope = (low.state("energy")[0] - high.state("energy")[0]) / (2 * h)
        work = sum(f[3 + k] * (b[k] - a[k]) / (2 * h) for a, f, b in zip(*rows) for k in range(3))
        yield "force", abs(work - slope) < 1e-6, f"force gives {work:.9g}, energy {slope:.9g}"
    return r


def sq_torsion_plane_case(exe):
    r = evolver(exe, FIXTURES / "plane_string.fe", "", prepend="define edge attribute sq_torsion_mark "
                "integer\nquantity probe info_only method sq_torsion global\n")
    yield "survives", r.rc == 0, r.why()
    yield "error_raised", "ERROR 6101" in r.out, "no ERROR 6101"
    return r


def plane_quadratic_case(exe, fixture, args=()):
    """The quadratic model and "lagrange 2" describe the same curved elements, so energies,
    and forces as seen in the motion, must agree."""
    def run(model):
        # Bend the edges, so that their midpoints matter.
        return evolver(exe, FIXTURES / fixture, f"r\n{model}\n"
                       "foreach vertex vv do { vv.x += 0.04*sin(9*vv.x+5*vv.y); vv.y += 0.04*cos(7*vv.x-4*vv.y) }\n"
                       'recalc\nprintf "@@ST start %.17g %.17g\\n",total_energy,total_area\n'
                       'm 0.01\ng 5\nprintf "@@ST moved %.17g %.17g %.17g\\n",total_energy,total_area,'
                       "sum(vertex,x^2+3*y^2+x*y)\n", args=args)
    q, l = run("quadratic"), run("lagrange 2")
    yield "survives", q.ended, q.why()
    yield "reference_usable", l.state("moved") is not None and l.state("start")[1] > 1, l.why()
    for label in ("start", "moved"):
        yield label, *close(q.state(label), l.state(label), 1e-9)
    return q


LINEAR_ONLY = {  # fixture: (commands before measuring, methods only for the linear model)
    "quantity_string.fe": (
        "foreach vertex vv do { vv.x += .03*sin(5*vv.id); vv.y += .03*cos(3*vv.id) }\n",
        """uniform_knot_energy uniform_knot_energy_normalizer
        uniform_knot_normalizer1 uniform_knot_normalizer2 edge_knot_energy_normalizer
        simon_knot_energy_normalizer edge_min_knot_energy edge_knot_energy edge_edge_knot_energy
        buck_knot_energy proj_knot_energy sin_knot_energy circle_knot_energy twist writhe
        average_crossings true_writhe true_average_crossings knot_thickness_0 knot_thickness
        knot_thickness_p knot_thickness_p2 knot_thickness2 knot_local_thickness
        curvature_binormal ddd_gamma_sq local_hooke_energy"""),
    "quantity_cube.fe": (
        "foreach vertex vv do { vv.x := .4*(vv.x-.5); vv.y := .4*(vv.y-.5); vv.z := .4*(vv.z-.5) }\n",
        """area_square klein_length klein_area spherical_area laplacian_mean_curvature
        facet_knot_energy facet_knot_energy_fix bi_surface sphere_knot_energy
        curvature_function carter_energy"""),
    "plane_sheet.fe": ("r\n", "stokes2d stokes2d_laplacian mughal_far_field"),
}
# The manual limits some of these to the linear model too, but they work in the others.
ANY_MODEL = ("edge_length", "knot_energy", "charge_gradient", "johndust", "pos_area_hess",
             "spherical_arc_length")


def probe_define(method):
    integrand = " scalar_integrand: x^2+1" if method == "bi_surface" else ""
    return f"define quantity probe info_only method {method} global{integrand}\n"


def linear_only_case(exe, model, setup, method, args=()):
    """A method for the linear model must be refused in the others, and work again after."""
    show = 'printf "@@ST {} %.17g\\n",probe.value\n'.format
    check = (mark("{0}") + "print probe.value\n" + mark("{0}END")).format
    script = setup + probe_define(method) + "recalc\n" + show("start")
    for name, change in (("quadratic", "quadratic"), ("lagrange", "lagrange 3")):
        script += (change + "\n" + check(name) + "linear\nrecalc\n" + show("after_" + name))
    r = evolver(exe, FIXTURES / model, script, args=args, timeout=20)
    yield "survives", r.ended, r.why()
    start = r.state("start")
    yield "works_in_linear", start is not None and math.isfinite(start[0]), f"value {start}"
    for name in ("quadratic", "lagrange"):
        yield f"refused_in_{name}", "ERROR 6102" in r.between(name, name + "END"), "no ERROR 6102"
        yield f"works_after_{name}", *close(r.state("after_" + name), start, 1e-9)
    return r


def linear_only_energy_case(exe, method, error, args=()):
    """As an energy such a method stops every change of model with an error. The change back
    to the linear model must still be completed, and evolving must work again."""
    show = 'printf "@@ST {} %.17g %.17g\\n",total_energy,probe.value\n'.format
    script = "recalc\n" + show("start")
    ways = ("quadratic", "lagrange 3", "lagrange 3\nquadratic", "quadratic\nlagrange 3")
    for k, change in enumerate(ways):
        script += mark(f"M{k}") + change + "\nrecalc\ng\n" + mark(f"M{k}END")
        script += "linear\n" + mark(f"B{k}") + "recalc\n" + mark(f"B{k}END") + show(f"back{k}")
    script += mark("GO") + "m 1e-5\ng\n" + mark("GOEND")
    r = evolver(exe, FIXTURES / "quantity_string.fe", script, args=args, timeout=30,
                prepend=f"quantity probe energy method {method} global\n")
    yield "survives", r.ended, r.why()
    for k in range(len(ways)):
        yield f"refused_{k}", error in r.between(f"M{k}", f"M{k}END"), f"no {error}"
        yield f"no_error_after_{k}", "ERROR" not in r.between(f"B{k}", f"B{k}END"), \
            r.between(f"B{k}", f"B{k}END")
        yield f"same_after_{k}", *close(r.state(f"back{k}"), r.state("start"), 1e-9)
    go = r.between("GO", "GOEND")
    yield "evolves", "ERROR" not in go and "energy:" in go, go
    return r


def any_model_case(exe, method):
    """Methods that work in every model must not be refused."""
    show = 'printf "@@ST {} %.17g\\n",probe.value\n'.format
    r = evolver(exe, FIXTURES / "quantity_cube.fe",
                probe_define(method) + "quadratic\nrecalc\n" + show("quadratic")
                + "lagrange 3\nrecalc\n" + show("lagrange"))
    yield "survives", r.ended, r.why()
    yield "accepted", "ERROR" not in r.out, r.out[-300:]
    for name in ("quadratic", "lagrange"):
        got = r.state(name)
        yield name, got is not None and math.isfinite(got[0]), f"value {got}"
    return r


CONVERTED = {  # fixture: (total, methods that need lengths of edges or areas of facets)
    "quantity_string.fe": ("total_length", """uniform_knot_energy knot_thickness_p
        knot_thickness_p2 local_hooke_energy ddd_gamma_sq"""),
    "quantity_cube.fe": ("total_area", "facet_knot_energy facet_knot_energy_fix bi_surface"),
}


def converted_case(exe, model, total, method, args=()):
    """Converting everything to named quantities must not change a method's value or forces.
    The method asks for lengths or areas, which are then evaluated as quantities too."""
    show = ('printf "@@ST {} %.17g %.17g %.17g %.17g\\n",probe.value,total_energy,' + total
            + ",sum(vertex,abs(v_force[1])+2*abs(v_force[2])+3*abs(v_force[3]))\n").format
    bend = LINEAR_ONLY["quantity_string.fe"][0] if "string" in model else ""
    script = bend + probe_define(method).replace("info_only", "energy") + "recalc\nm 0\nCONVERT\ng\n"
    plain, converted = (evolver(exe, FIXTURES / model, script.replace("CONVERT", c) + show("end"),
                                args=args, timeout=30)
                        for c in ("", "convert_to_quantities"))
    yield "survives", converted.ended, converted.why()
    start = plain.state("end")
    yield "reference_usable", start is not None and start[0] > 1e-3 and start[3] > 1e-3, plain.why()
    yield "same", *close(converted.state("end"), start, 1e-9)
    return converted


def attribute_errors_case(exe):
    """Errors while evaluating a quantity on one element must not use up anything."""
    bad = mark("BAD{0}") + "print facet[1].probe\n" + mark("BAD{0}END")
    show = 'printf "@@ST {} %.17g %.17g\\n",total_length,sum(edge,length)\n'.format
    r = evolver(exe, FIXTURES / "string_face.fe",
                probe_define("facet_area") + "convert_to_quantities\nrecalc\n" + show("start")
                + "".join(bad.format(k) for k in range(8)) + "recalc\n" + show("end"))
    yield "survives", r.ended, r.why()
    for k in (0, 7):
        yield f"error_{k}", "ERROR 5996" in r.between(f"BAD{k}", f"BAD{k}END"), "no ERROR 5996"
    yield "still_works", *close(r.state("end"), r.state("start"), 1e-9)
    return r


BAD_DEFINITIONS = {  # name: the rest of "define ", with an error in it
    "unknown_name": "quantity bad info_only method edge_scalar_integral global scalar_integrand: nonsense",
    "syntax": "quantity bad info_only method edge_scalar_integral global scalar_integrand: x^^2",
    "second_method": "quantity bad energy method edge_length global "
                     "method edge_scalar_integral global scalar_integrand: nonsense",
    "vector": "quantity bad info_only method edge_vector_integral global "
              "vector_integrand: q1: x q2: nonsense q3: 0",
    "vector_gap": "quantity bad info_only method edge_vector_integral global "
                  "vector_integrand: q1: x q3: 0",
    "no_integrand": "quantity bad info_only method edge_scalar_integral global",
    "no_method": "quantity bad info_only method nosuch global",
    "no_target": "quantity bad fixed = method edge_length global",
    "function": "quantity bad info_only function shared.value + nonsense",
    "shared": "quantity bad info_only global_method shared "
              "method edge_scalar_integral global scalar_integrand: nonsense",
    "instance": "method_instance bad method edge_scalar_integral global scalar_integrand: nonsense",
    "instance_no_integrand": "method_instance bad method edge_scalar_integral global",
    "instance_no_method": "method_instance bad method nosuch",
}


def bad_definition_case(exe, definition):
    """A definition with an error must leave nothing behind, so that the name is free, and
    everything else works as if it had not been tried."""
    r = evolver(exe, FIXTURES / "quantity_string.fe",
                "define method_instance shared method edge_length\n"
                "define quantity other info_only method shared\n"
                "set edge method_instance shared where id < 4\n"
                + mark("BAD") + "define " + definition + "\n" + mark("BADEND")
                + mark("USE") + "foreach edge ee where ee.id==1 do print ee.bad\n" + mark("USEEND")
                + 'printf "@@ST other %.17g %.17g\\n",other.value,sum(edge where id<4,length)\n'
                + mark("NEW") + "define quantity bad info_only method edge_scalar_integral global "
                "scalar_integrand: 2\n" + mark("NEWEND")
                + 'printf "@@ST bad %.17g %.17g\\n",bad.value,2*sum(edge,length)\n'
                + mark("GO") + "g\nconvert_to_quantities\ng\n" + mark("GOEND"))
    yield "survives", r.ended, r.why()
    yield "error_raised", "ERROR" in r.between("BAD", "BADEND"), "no error"
    yield "not_defined", "ERROR 3458" in r.between("USE", "USEEND"), r.between("USE", "USEEND")
    yield "name_free", "ERROR" not in r.between("NEW", "NEWEND"), r.between("NEW", "NEWEND")
    for name in ("other", "bad"):
        got = r.state(name) or [0, 1]
        yield f"{name}_right", *close(got[:1], got[1:], 1e-9)
    yield "evolves", "ERROR" not in r.between("GO", "GOEND"), r.between("GO", "GOEND")
    return r


def bad_forward_case(exe):
    """After an error, something declared before can still be defined."""
    good = "method edge_scalar_integral global scalar_integrand: 2\n"
    bad = good.replace("2", "nonsense")
    script = ""
    for what in ("quantity fwd", "method_instance fwdm"):
        kind = " info_only " if "quantity" in what else " "
        script += (f"define {what};\n" + mark("BAD" + what[-1]) + f"define {what}{kind}{bad}"
                   + mark("BADEND" + what[-1]) + f"define {what}{kind}{good}")
    r = evolver(exe, FIXTURES / "quantity_string.fe",
                script + "define quantity fq info_only global_method fwdm\n"
                'printf "@@ST end %.17g %.17g %.17g\\n",fwd.value,fq.value,2*sum(edge,length)\n')
    yield "survives", r.ended, r.why()
    for c in "dm":
        yield f"error_raised_{c}", "ERROR" in r.between("BAD" + c, "BADEND" + c), "no error"
    end = r.state("end") or [0, 0, 1]
    yield "right", *close(end[:2], end[2:] * 2, 1e-9)
    return r


BAD_LIMITS = {  # name: (kind, the rest of a definition of "bad", with an error in it)
    "constraint_name": ("constraint", "formula: x^2 + nonsense"),
    "constraint_syntax": ("constraint", "formula: x^^2"),
    "constraint_no_formula": ("constraint", "x^2"),
    "constraint_energy": ("constraint", "formula: x = 5 energy: e1: nonsense"),
    "constraint_no_energy": ("constraint", "formula: x = 5 energy: nonsense"),
    "constraint_content": ("constraint", "formula: x = 5 content: c1: x c2: nonsense"),
    "constraint_global": ("constraint", "global formula: nonsense"),
    "constraint_one_sided": ("constraint", "nonnegative formula: nonsense"),
    "boundary_name": ("boundary", "parameters 1 x1: p1 x2: nonsense x3: 0"),
    "boundary_gap": ("boundary", "parameters 1 x1: p1 x3: 0"),
    "boundary_energy": ("boundary", "parameters 1 x1: p1 x2: 0 x3: 0 energy: e1: nonsense"),
}
GOOD_LIMITS = {"constraint": "formula: y = {}", "boundary": "parameters 1 x1: p1 x2: {} x3: 0"}


def bad_limit_case(exe, kind, rest, name="bad"):
    """A constraint or boundary whose definition has an error must not be defined at all. If
    it was defined or declared before, it must stay as it was."""
    show = 'printf "@@ST {} %.17g\\n",vertex[2].y\n'.format
    bad = f"define {kind} {name} {rest}\n"
    good = (f"define {kind} {name} " + GOOD_LIMITS[kind] + "\n").format
    r = evolver(exe, FIXTURES / "quantity_string.fe",
                mark("BAD") + bad + mark("BADEND")
                + 'printf "@@ST high %d\\n",high_' + kind + "\n"
                + mark("USE") + f"set vertex[2] {kind} {name}\nrecalc\n" + mark("USEEND")
                + f"define {kind} {name};\n" + bad
                + mark("GOOD") + good(3) + f"set vertex[2] {kind} {name}\nrecalc\n" + show("new")
                + mark("GOODEND") + bad + "recalc\n" + show("kept")
                + f"define {kind} {name};\nrecalc\n" + show("declared")
                + mark("AGAIN") + good(4) + "recalc\n" + show("redefined") + "g\n" + mark("AGAINEND"))
    yield "survives", r.ended, r.why()
    yield "error_raised", "ERROR" in r.between("BAD", "BADEND"), "no error"
    yield "not_defined", r.state("high") == [-1] and "ERROR" in r.between("USE", "USEEND"), \
        f"highest {r.state('high')}, {r.between('USE', 'USEEND')}"
    for part in ("GOOD", "AGAIN"):
        yield f"{part.lower()}_accepted", "ERROR" not in r.between(part, part + "END"), \
            r.between(part, part + "END")
    for label, y in (("new", 3), ("kept", 3), ("declared", 3), ("redefined", 4)):
        yield label, *close(r.state(label), [y], 1e-9)
    return r


def redefined_energy_case(exe, kind, convert):
    """The energy must follow a new definition, also after converting to named quantities."""
    first = {"constraint": "formula: z = {}", "boundary": "parameters 1 x1: p1 x2: p1 x3: {}"}[kind]
    script = f"define {kind} bad " + first.format(2) + " energy: e1: x+1\n"
    script += f"set vertex[7] {kind} bad\nset vertex[8] {kind} bad\n" + convert
    sides = {"first": "vertex[7].x+vertex[8].x+2", "second": "3*vertex[7].x+3*vertex[8].x+10",
             "none": "0"}
    for label, energy in (("first", None), ("failed", " energy: e1: nonsense"),
                          ("second", " energy: e1: 3*x+5"), ("none", ""),
                          ("third", " energy: e1: x+1")):
        if energy is not None:
            script += f"define {kind} bad " + first.format(3) + energy + "\n"
        side = sides[{"failed": "first", "third": "first"}.get(label, label)]
        script += (mark("R" + label) + "recalc\n" + mark("R" + label + "END")
                   + f'printf "@@ST {label} %.17g %.17g\\n",total_energy-total_length,{side}\n')
    r = evolver(exe, FIXTURES / "quantity_string.fe",
                script + mark("GO") + "m 1e-4\ng 3\n" + mark("GOEND"))
    yield "survives", r.ended, r.why()
    for label in ("first", "failed", "second", "none", "third"):
        out = r.between("R" + label, "R" + label + "END")
        yield f"{label}_quiet", "ERROR" not in out and "WARNING" not in out, out
        got = r.state(label) or [0, 1]
        yield label, *close(got[:1], got[1:], 1e-9)
    yield "evolves", "ERROR" not in r.between("GO", "GOEND"), r.between("GO", "GOEND")
    return r


# Content integrals on a constraint or boundary.  The two count with opposite signs.
CONTENT = {
    "wall": dict(  # strings: content at the ends of the curve
        constraint="formula: y = 0 content: c1: x*x+3",
        boundary="parameters 1 x1: p1 x2: 0 content: c1: x*x+3",
        params="vv.p1 := vv.sx",
        element="vertex", where="id <= 2", one="2", delete="delete edge where id == 2",
        signs=dict(constraint=-1, boundary=1),
        content="sum(vertex vv where vv on_{0} late,(vv.x>0.5?1:-1)*(vv.x^2+3))"),
    "box": dict(  # facets: content along the rim
        constraint="formula: z = 0 content: c1: -2*y c2: 0 c3: 0",
        boundary="parameters 2 x1: p1 x2: p2 x3: 0 content: c1: -2*y c2: 0 c3: 0",
        params="vv.p1 := vv.sx; vv.p2 := vv.sy",
        element="edge", where="id <= 4", one="3", delete="delete edge where original == 3",
        # Deleting an inner edge merges a rim edge with the one next to it.
        weed="foreach edge ee where not ee on_{0} late and sum(ee.facet ff,"
             "sum(ff.edge eb where eb on_{0} late,1)) == 1 do {{ delete ee; break }}",
        signs=dict(constraint=1, boundary=-1),
        content="sum(edge ee where ee on_{0} late,"
                "(ee.vertex[1].y+ee.vertex[2].y)*abs(ee.x))"),
}


def content_case(exe, model, kind, start):
    """Content must count the same however the constraint or boundary was attached."""
    m = CONTENT[model]
    element, where, sign = m["element"], m["where"], m["signs"][kind]
    tail = {"boundary": "boundary late", "constraint": "0 constraint late"}[kind]
    loaded = start.startswith("loaded")
    macros = {"LIMIT": f"{kind} late {m[kind]}" if loaded else "",
              "END1": "0 " + (tail if loaded else "0"), "END2": "1 " + (tail if loaded else "0"),
              "RIM": tail if loaded else "0", "ONRIM": f"{kind} late" if loaded else ""}
    show = ('recalc\nprintf "@@ST {} %.17g %.17g\\n",body[1].volume,'
            + m["content"].format(kind) + "\n").format
    script = "define vertex attribute sx real\ndefine vertex attribute sy real\n"
    script += "set vertex sx x\nset vertex sy y\n"
    script += "convert_to_quantities\n" if start.endswith("converted") else ""
    if not loaded:
        script += f"define {kind} late {m[kind]}\nset vertex {kind} late where {where}\n"
        if kind == "boundary":
            script += f"foreach vertex vv where vv.{where} do {{ {m['params']} }}\n"
        if element == "edge":
            script += f"set edge {kind} late where {where}\n"
    one = f"{element}[{m['one']}] {kind} late\n"
    script += (mark("GO") + show("all") + "unset " + one + show("less") + "set " + one
               + show("back") + "r\n" + show("refined")
               + (m["weed"].format(kind) + "\n" + show("weeded") if "weed" in m else "")
               + m["delete"] + "\n" + show("deleted")
               + f"unset {element} {kind} late\n" + show("none") + mark("GOEND"))
    r = evolver(exe, FIXTURES / f"content_{model}.fe", script,
                prepend="".join(f"#define {k} {v}\n" for k, v in macros.items()))
    yield "survives", r.ended, r.why()
    yield "quiet", "ERROR" not in r.out and "WARNING" not in r.out, r.between("GO", "GOEND")
    area = (r.state("none") or [float("nan")])[0]
    for label, own in (("all", 1), ("less", 1), ("back", 1), ("refined", 1), ("deleted", area)):
        volume, content = r.state(label) or [float("nan")] * 2
        yield label, *close([volume], [own + sign * content], 1e-9)
    if "weed" in m:  # moves the side facets within their planes only
        volume, content = r.state("weeded") or [float("nan")] * 2
        yield "weeded", *close([volume], [1 + sign * content], 1e-9)
    return r


def instance_modulus_case(exe, args=()):
    """A method instance with modulus 0 adds nothing to the energy."""
    show = 'recalc\nprintf "@@ST {} %.17g %.17g\\n",total_energy,{}*total_length\n'.format
    r = evolver(exe, FIXTURES / "quantity_string.fe",
                "define method_instance mm method edge_length global\n"
                "define quantity mq energy method mm\n" + show("on", 2)
                + "mm.modulus := 0\n" + show("off", 1) + "mm.modulus := 1\n" + show("again", 2),
                args=args)
    yield "survives", r.ended, r.why()
    for label in ("on", "off", "again"):
        got = r.state(label) or [0, 1]
        yield label, *close(got[:1], got[1:], 1e-9)
    return r


def metric_length_case(exe, model, setup, args=()):
    """metric_edge_length must agree with the same integral written out, in its value, its
    forces (the g step) and its Hessian."""
    tension = f"set {'edge' if model else 'facet'} tension 0\n"
    metric = "sqrt((1+x^2)*x4^2+2*x*y*x4*x5+(2+y^2)*x5^2+0.2*z*x5*x6+(1+z^2)*x6^2)"
    quantity = "quantity probe energy method {} global\n".format
    show = 'recalc\nprintf "@@ST {} %.17g %.17g\\n",probe.value,sum(vertex,x+2*y+3*z)\n'.format
    script = (setup + "r\n" + tension + show("start")
              + "m 0.01\ng\n" + show("moved") + "hessian\n" + show("hessian"))
    runs = [evolver(exe, FIXTURES / "metric_loop.fe", script, args=args, prepend=model + q)
            for q in (quantity("metric_edge_length"),
                      quantity("edge_general_integral") + f"scalar_integrand: {metric}\n")]
    yield "survives", runs[0].ended, runs[0].why()
    start, moved = (runs[1].state(k) or [0, 0] for k in ("start", "moved"))
    yield "reference_usable", start[0] > 12 and abs(moved[1] - start[1]) > 1e-3, f"{start}, {moved}"
    for label in ("start", "moved", "hessian"):
        yield label, *close(runs[0].state(label), runs[1].state(label), 1e-9)
    return runs[0]


def metric_error_case(exe, metric):
    """Without a metric given by formulas the method must say so, and nothing else."""
    text = ("string\n" + metric + "\nquantity probe info_only method metric_edge_length global\n"
            "vertices\n1 0.1 0.2 0\n2 0 0.2 0.3\nedges\n1 1 2\n")
    with tempfile.TemporaryDirectory() as d:
        (Path(d) / "m.fe").write_text(text)
        r = evolver(exe, Path(d) / "m.fe", "")
    yield "survives", r.ended, r.why()
    yield "refused", "ERROR 1583" in r.out and "WARNING" not in r.out, r.out[:200]
    return r


def metric_four_dims_case(exe):
    """metric_facet_area in four dimensions must move the surface like the built-in area."""
    text = ("space_dimension 4\nmetric\n1 0 0 0\n0 1 0 0\n0 0 1+x^2 0\n0 0 0 1\n"
            "quantity probe energy method metric_facet_area global\nvertices\n"
            "1 0 0 0 0 fixed\n2 1 0 0 0.1 fixed\n3 1 1 0.2 0 fixed\n4 0 1 0 0 fixed\n"
            "edges\n1 1 2\n2 2 3\n3 3 4\n4 4 1\nfaces\n1 1 2 3 4\n")
    show = 'printf "@@ST {} %.17g %.17g\\n",probe.value,sum(vertex,x+2*y+3*z+4*x4)\n'.format
    with tempfile.TemporaryDirectory() as d:
        (Path(d) / "m.fe").write_text(text)
        script = "r\nr\n{}m 0.01\nrecalc\n" + show("start") + "g 3\n" + show("moved")
        r, ref = (evolver(exe, Path(d) / "m.fe", script.replace("{}", off))
                  for off in ("set facet tension 0\n", "probe.modulus := 0\n"))
    yield "survives", r.ended, r.why()
    start, moved = (ref.state(k) or [0, 0] for k in ("start", "moved"))
    yield "reference_usable", abs(moved[1] - start[1]) > 1e-4, f"{start}, {moved}"
    yield "moved", *close((r.state("moved") or [0, 0])[1:], moved[1:], 1e-9)
    return r


def metric_totals_case(exe, model, method):
    """Lengths and areas with a metric must stay the same after converting to named
    quantities, also when another quantity uses the same method."""
    show = ('recalc\nprintf "@@ST {} %.17g %.17g %.17g\\n",total_area,'
            "sum(edge,length),sum(facet,area)\n").format
    r = evolver(exe, FIXTURES / "metric_loop.fe",
                "r\n" + show("plain") + "convert_to_quantities\n" + show("converted"),
                prepend=model + (f"quantity probe energy method {method} global\n"
                                 if method else ""))
    yield "survives", r.ended, r.why()
    yield "reference_usable", min((r.state("plain") or [0])[:2]) > 1, str(r.state("plain"))
    yield "same", *close(r.state("converted"), r.state("plain"), 1e-9)
    return r


def edge_tension_case(exe, setup, args=()):
    """Edges of a film with a tension must move it the same after converting to named
    quantities, whether the tension was set before or after."""
    show = ('recalc\nprintf "@@ST {} %.17g %.17g\\n",total_energy,'
            "sum(vertex,x+2*y+3*z)\n").format
    tension, convert = "set edge tension 0.5 where id < 20\n", "convert_to_quantities\n"
    script = ("m 0.001\n" + show("start") + "g 3\nr\ng 2\n" + show("refined")
              + "u\nV\ng 2\n" + show("changed"))
    runs = [evolver(exe, FIXTURES / "quantity_cube.fe", setup + first + script, args=args)
            for first in (tension, tension + convert, convert + tension)]
    yield "survives", all(r.ended for r in runs), "; ".join(r.why() for r in runs)
    plain = evolver(exe, FIXTURES / "quantity_cube.fe", setup + script, args=args)
    yield "reference_usable", diff(runs[0].state("start"), plain.state("start")) > 0.01, "no tension"
    for r, when in zip(runs[1:], ("before", "after")):
        for label in ("start", "refined", "changed"):
            yield f"{label}_set_{when}", *close(r.state(label), runs[0].state(label), 1e-9)
    return runs[1]


def edge_tension_energy_case(exe, model, setup):
    """The tension of the edges of a converted film must add its part to the energy, also
    after an error in the same command, and after dumping and loading the surface,
    also in addition to itself."""
    show = ('recalc\nprintf "@@ST {} %.17g %.17g %.17g\\n",total_energy,sum(facet,area*density)'
            "+sum(edge,length*tension),sum(edge,length*tension)\n").format
    r = evolver(exe, FIXTURES / model,
                setup + "set body density 0\nconvert_to_quantities\n"
                "{ set edge tension 2 where id < 4; print log(-vertex_count) }\n" + show("set")
                + 'dump "e.dmp"\nload "e.dmp"\n' + show("loaded")
                + ("" if "lagrange" in setup else 'addload "e.dmp"\n' + show("added")))
    yield "survives", r.ended, r.why()
    yield "error_raised", "ERROR" in r.out, "no error"
    for label in ("set", "loaded") + (() if "lagrange" in setup else ("added",)):
        got = r.state(label) or [0, 1, 0]
        yield f"{label}_tension", got[2] > 1, f"{got}"
        yield label, *close(got[:1], got[1:2], 1e-9)
    return r


# Curve for edges with tension in a metric, inside the Klein disk.
METRIC_EDGES = """vertices
1 0.1 0.2 0
2 -0.3 0.4 0.1
3 -0.2 -0.3 0
4 0.4 -0.1 0.2
edges
1 1 2
2 2 3
3 3 4
4 4 1
5 1 3
faces
1 1 2 -5
2 5 3 4
"""
EDGE_METRICS = {
    "klein": "klein_metric\n",
    "conformal": "conformal_metric 1+x^2+y\n",
    "full": "metric\n1+x^2 x*y 0\nx*y 2+y^2 0.1*z\n0 0.1*z 1+z^2\n",
}


def metric_tension_case(exe, head, setup):
    """With a metric and only edges that count, the energy must be proportional to the
    tension, and the force at a vertex must be the derivative of the energy."""
    energy = 'recalc\nprintf "@@ST {} %.17g\\n",total_energy\n'.format
    with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
        model = Path(tmp) / "metric_edges.fe"
        model.write_text(head + METRIC_EDGES)
        r = evolver(exe, model,
                    "metric_conversion off\nset facet tension 0\n" + setup
                    + "set edge tension 0.5\n" + energy("half") + "set edge tension 2\n"
                    + energy("two") + "m 1e-6\nx0 := vertex[1].x\ng\n"
                    'printf "@@ST force %.17g\\n",(vertex[1].x-x0)*1e6\n'
                    "vertex[1].x := x0 + 1e-5\n" + energy("up")
                    + "vertex[1].x := x0 - 1e-5\n" + energy("down"))
    got = {k: (r.state(k) or [float("nan")])[0] for k in ("half", "two", "force", "up", "down")}
    yield "survives", r.ended, r.why()
    yield "counted", got["two"] > 1, f"energy {got['two']}"
    yield "energy", *close([4*got["half"]], [got["two"]], 1e-9)
    yield "force", *close([got["force"]], [(got["down"] - got["up"])/2e-5], 1e-4)
    return r


def length_totals_case(exe, text, setup, args=()):
    """Lengths, areas and the Euclidean measure must be the same before and after converting
    to named quantities, also when tensions are not 1 and after the surface moved."""
    show = ('recalc\nprintf "@@ST {} %.17g %.17g %.17g %.17g %.17g\\n",total_energy,total_area,'
            "total_length,sum(edge,length),sum(facet,area)\n").format
    states, euclid = [], []
    for convert in ("", "convert_to_quantities\n"):
        with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
            model = Path(tmp) / "metric_edges.fe"
            model.write_text(text)
            r = evolver(exe, model,
                        "r\n" + setup + "set facet tension 3 where id < 3\n"
                        "set edge tension 2 where id < 3\n" + convert + show("start")
                        + "i\ng 3\n" + show("moved"), args)
        yield ("converted" if convert else "plain") + "_survives", r.ended, r.why()
        states.append([r.state(k) or [0] for k in ("start", "moved")])
        euclid.append([float(x) for x in re.findall(r"Euclidean measure: *(\S+)", r.out)])
    yield "reference_usable", min(states[0][0][:4]) > 0.1, f"{states[0][0]}"
    yield "start", *close(states[1][0], states[0][0], 1e-9)
    yield "moved", *close(states[1][1], states[0][1], 1e-9)
    if "conformal" in text:
        yield "euclidean_counted", min(euclid[0] + euclid[1] + [1]) > 0.1, f"{euclid}"
        yield "euclidean", *close(euclid[1], euclid[0], 1e-9)
    return r


SIMPLEX_PAIR = """vertices
1 0 0 0 0 fixed
2 1 0 0 0 fixed
3 0 1 0 0.1 fixed
4 0 0 1 0.2
5 -1 0.2 0.1 0.3 fixed
faces
1 1 2 3 4
2 1 3 5 4
"""


def simplex_converted_case(exe, args=()):
    """Converting a simplex surface to named quantities must not change it, and a conformal
    metric must count like the same full metric."""
    show = ('recalc\nprintf "@@ST {} %.17g %.17g %.17g\\n",total_energy,total_area,'
            "sum(facet,area)\n").format
    head = "simplex_representation\nspace_dimension 4\nsurface_dimension 3\n"
    full = "metric\n" + "\n".join(" ".join("1+x^2" if i == j else "0" for j in range(4))
                                  for i in range(4)) + "\n"
    runs = {}
    for name, metric, convert in (
            ("plain", "", ""), ("converted", "", "convert_to_quantities\n"),
            ("full", full, "convert_to_quantities\n"),
            ("conformal", "conformal_metric 1+x^2\n", "convert_to_quantities\n")):
        with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
            model = Path(tmp) / "simplex_pair.fe"
            model.write_text(head + metric + SIMPLEX_PAIR)
            r = runs[name] = evolver(exe, model, convert + "set facet tension 2 where id == 2\n"
                                     + show("start") + "m 0.05\ng 3\n" + show("moved")
                                     + "hessian\n" + show("hessian"), args)
        yield f"{name}_survives", r.ended, r.why()
        yield f"{name}_counted", min(r.state("start") or [0]) > 0.1, f"{r.state('start')}"
    for step in ("start", "moved", "hessian"):
        yield step, *close(runs["converted"].state(step), runs["plain"].state(step), 1e-9)
        yield f"metric_{step}", *close(runs["conformal"].state(step), runs["full"].state(step),
                                       1e-9)
    return runs["converted"]


SIMPLEX_FOLD = """vertices
1 0 0 0 fixed
2 0.4 0 0 fixed
3 0 0.4 0.1
4 -0.1 0 0.4 fixed
5 -0.2 0.5 0.1 fixed
faces
1 1 2 3
2 1 3 4
3 4 3 5
4 5 3 2
"""


def simplex_metric_case(exe, metric, text=SIMPLEX_PAIR, dimension=3, args=()):
    """The built-in simplex model must heed the metric, and give the same as after
    converting to named quantities."""
    show = ('recalc\nprintf "@@ST {} %.17g %.17g %.17g\\n",total_energy,total_area,'
            "sum(vertex,x+2*y+3*z)\n").format
    head = (f"simplex_representation\nspace_dimension {dimension + 1}\n"
            f"surface_dimension {dimension}\n")
    runs = {}
    for name, used, convert in (("flat", "", ""), ("plain", metric, ""),
                                ("converted", metric, "convert_to_quantities\n")):
        with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
            model = Path(tmp) / "simplex_metric.fe"
            model.write_text(head + used + text)
            r = runs[name] = evolver(exe, model, convert + "set facet tension 2 where id == 2\n"
                                     + show("start") + "i\nm 0.05\ng 3\n" + show("moved"), args)
        yield f"{name}_survives", r.ended, r.why()
    flat, plain = (runs[k].state("start") or [0, 0, 0] for k in ("flat", "plain"))
    yield "metric_counts", abs(plain[1] - flat[1]) > 0.01, f"{flat}, {plain}"
    for step in ("start", "moved"):
        yield step, *close(runs["plain"].state(step), runs["converted"].state(step), 1e-9)
    moved = runs["plain"].state("moved") or plain
    yield "reference_usable", abs(moved[2] - plain[2]) > 1e-4, f"{plain}, {moved}"
    if "conformal" in metric:
        euclid = [re.findall(r"Euclidean measure: *(\S+)", runs[k].out)
                  for k in ("plain", "converted")]
        yield "euclidean", all(len(e) == 1 and abs(float(e[0]) - flat[1]) < 1e-9
                               for e in euclid), f"{euclid}, {flat[1]}"
    return runs["plain"]


def simplex_klein_refused_case(exe):
    """Areas in a Klein metric are only known for triangles."""
    with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
        model = Path(tmp) / "simplex_klein.fe"
        model.write_text("simplex_representation\nspace_dimension 4\nsurface_dimension 3\n"
                         "klein_metric\n" + SIMPLEX_PAIR)
        r = evolver(exe, model, "")
    yield "survives", r.ended, r.why()
    yield "refused", "ERROR 6109" in r.out, r.out[:200]
    return r


# A tetrahedron in the simplex model, with its edges listed or not.
SIMPLEX_TETRA = """simplex_representation
surface_dimension 2
{}vertices
1 0 0 0
2 1 0 0
3 0 1 0
4 0 0 1
{}faces
1 1 3 2
2 1 4 3
3 1 2 4
4 2 3 4
"""
SIMPLEX_TETRA_EDGES = "edges\n1 1 2\n2 1 3\n3 1 4\n4 2 3\n5 2 4\n6 3 4\n"

# Methods that walk the facet-edges of a soap film, or need two edges at every vertex.
# The simplex model has no facet-edges, and edges only where the datafile lists them.
NOT_SIMPLEX = ("string_gravity", "mean_curvature_integral", "mean_curvature_integral_A",
               "gauss_curvature_integral", "levine_energy", "star_gauss_curvature",
               "sq_gauss_curvature", "sq_mean_curvature", "eff_area_sq_mean_curvature",
               "normal_sq_mean_curvature", "star_sq_mean_curvature",
               "star_eff_area_sq_mean_curvature", "star_normal_sq_mean_curvature",
               "star_perp_sq_mean_curvature", "stokes2d", "stokes2d_laplacian",
               "dihedral_hooke", "sqcurve_string", "sqcurve_string_marked", "sqcurve2_string",
               "sqcurve3_string", "sq_mean_curv_cyl", "sq_gaussian_curv_cyl",
               "sphere_knot_energy", "knot_local_thickness", "curvature_function",
               "curvature_binormal")


def simplex_not_simplex_case(exe, method, edges, setup=""):
    """Before the fix these crashed, hung or gave 0 in the simplex model. They must be
    refused with an error that names the method."""
    with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
        model = Path(tmp) / "simplex_tetra.fe"
        use = "info_only" if method == "stokes2d_laplacian" else "energy"  # has no gradient
        mark = ("define edge attribute sqcurve_string_mark integer\n"
                if method == "sqcurve_string_marked" else "")
        model.write_text(SIMPLEX_TETRA.format(
            f"{mark}quantity qq {use} method {method} global\n",
            SIMPLEX_TETRA_EDGES if edges else ""))
        r = evolver(exe, model, setup + "recalc\ng 1\n", timeout=30)
    yield "survives", r.ended, r.why()
    yield "refused", f"ERROR 6118: Method {method} " in r.out, r.out[-300:]
    yield "no_nan", not re.search(r"(?i)\bnan\b", r.out), "nan in the output"
    return r


def simplex_methods_kept_case(exe):
    """Methods that need no facet-edges still work in the simplex model, on listed edges
    and on facets."""
    head = ("quantity len info_only method edge_length global\n"
            "quantity knot info_only method edge_edge_knot_energy global\n"
            "quantity ar info_only method facet_area global\n")
    with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
        model = Path(tmp) / "simplex_tetra.fe"
        model.write_text(SIMPLEX_TETRA.format(head, SIMPLEX_TETRA_EDGES))
        r = evolver(exe, model, 'printf "@@ST q %.17g %.17g %.17g\\n",len.value,ar.value,'
                    "knot.value\n")
    yield "survives", r.ended, r.why()
    yield "loads", "ERROR" not in r.out, r.out[-300:]
    q = r.state("q")
    yield "length", *close(q[:1], [3 + 3 * math.sqrt(2)], 1e-12)
    yield "area", *close(q[1:2], [1.5 + math.sqrt(3) / 2], 1e-12)
    yield "knot", bool(q) and q[2] > 0 and math.isfinite(q[2]), f"{q}"
    return r


def simplex_square_curvature_case(exe, args=()):
    """square_curvature in a simplex datafile crashed without -q; it must be refused."""
    with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
        model = Path(tmp) / "simplex_tetra.fe"
        model.write_text(SIMPLEX_TETRA.format("square_curvature 1\n", ""))
        r = evolver(exe, model, "recalc\ng 1\n", args)
    yield "survives", r.ended or "ERROR 6119" in r.out, r.why()
    yield "refused", "ERROR 6119" in r.out, r.out[-300:]
    return r


SIMPLEX_WRAPS = {
    "torus": "simplex_representation\ntorus\n",
    "torus_first": "torus\nsimplex_representation\n",
    "torus_filled": "simplex_representation\ntorus_filled\n",
    "torus_group": 'simplex_representation\nsymmetry_group "torus"\n',
    "central_symmetry": 'simplex_representation\nsymmetry_group "central_symmetry"\n',
}


def simplex_wraps_case(exe, header, args=()):
    """Simplices have no edges for wraps: areas ignored the torus and lagrange crashed."""
    with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
        model = Path(tmp) / "simplex_wraps.fe"
        model.write_text(SIMPLEX_TETRA.format("", "").replace(
            "simplex_representation\n", header))
        r = evolver(exe, model, "recalc\nlagrange 2\n", args)
    yield "survives", r.ended or "ERROR 6121" in r.out, r.why()
    yield "refused", "ERROR 6121" in r.out, r.out[-300:]
    return r


# Two separate surfaces of 3-simplices in four dimensions, with some of their edges.
SIMPLEX_SOLIDS = """simplex_representation
space_dimension 4
surface_dimension 3
{}vertices
1 0 0 0 0
2 1 0.1 0 0.2
3 0 1.2 0.1 0.1
4 0.1 0 0.9 -0.2
5 0.9 1 1.1 0.3
6 3 0 0 0
7 4 0.2 0.1 0
8 3 1 0 0.1
9 3.1 0 1 0.2
edges
1 1 2 3
2 4 5 2
3 6 7 8
faces
1 1 2 3 4
2 2 3 4 5
3 6 7 8 9
"""


def simplex_pairs_forces_case(exe, method, surface, args=()):
    """The forces of the methods that weight pairs of vertices with areas must be the slope
    of the energy in the simplex model, and the energy must be that of a soap film."""
    h = 1e-5
    head = f"quantity pr energy method {method} global\n"
    with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
        model = Path(tmp) / "simplex_pairs.fe"
        film = None
        if surface == "solids":
            names = ["x1", "x2", "x3", "x4"]
        else:
            names = ["x1", "x2", "x3"]
        if method == "bi_surface":
            head += "scalar_integrand: exp(-(" + "+".join(
                f"{i + 1}*{c}^2" for i, c in enumerate(names)) + ")/4)\n"
        if surface == "solids":
            count, text = 9, SIMPLEX_SOLIDS.format(head)
        else:
            count = knot_surface_file(model, surface, head)
            film = evolver(exe, model, 'printf "@@ST end %.17g\\n",pr.value\n').state("end")
            # the same vertices and edges, with faces as lists of vertices
            text = ("simplex_representation\nsurface_dimension 2\n"
                    + model.read_text().partition("faces\n")[0] + "faces\n"
                    + "".join(f"{i} {a} {b} {c}\n"
                              for i, (a, b, c) in enumerate(KNOT_SURFACES[surface], 1)))
        model.write_text(text)
        script = ("set facet tension 0\nrecalc\n" 'printf "@@ST end %.17g\\n",pr.value\n'
                  "m 0\ng\nforeach vertex vv do "
                  f'printf "@@F{" %.12g"*len(names)}\\n",'
                  + ",".join(f"vv.v_force[{i + 1}]" for i in range(len(names))) + "\n")
        for v in range(1, count + 1):
            for c in names:
                script += (f"old := vertex[{v}].{c}\nvertex[{v}].{c} := old+{h}\nrecalc\n"
                           f"up := pr.value\nvertex[{v}].{c} := old-{h}\nrecalc\n"
                           f'printf "@@N %.12g\\n",(pr.value-up)/2/{h}\n'
                           f"vertex[{v}].{c} := old\n")
        r = evolver(exe, model, script, args)
    yield "survives", r.ended, r.why()
    forces = [float(x) for line in re.findall(r"@@F (.*)", r.out) for x in line.split()]
    slopes = [float(x) for x in re.findall(r"@@N (.*)", r.out)]
    yield ("usable", len(forces) == len(slopes) == count*len(names)
           and max(map(abs, slopes)) > 0.02, f"{slopes}")
    worst = max((abs(a - b) for a, b in zip(forces, slopes)), default=math.inf)
    yield "forces", worst < 1e-6, f"a force differs from the slope of the energy by {worst:.3g}"
    if film:
        yield "same_as_film", *close(r.state("end"), film, 1e-10)
    return r


def simplex_area_share_case(exe):
    """With an integrand of 1 between two surfaces, bi_surface is twice the product of their
    volumes, so the vertices of a 3-simplex must have a quarter of it each, not a third."""
    with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
        model = Path(tmp) / "simplex_share.fe"
        model.write_text(SIMPLEX_SOLIDS.format(
            "define vertex attribute bi_surface_attr integer\n"
            "quantity pr info_only method bi_surface global\nscalar_integrand: 1\n"))
        r = evolver(exe, model, "set vertex bi_surface_attr 1 where id > 5\nrecalc\n"
                    'printf "@@ST end %.17g %.17g\\n",pr.value,'
                    "2*sum(facet where id < 3,area)*sum(facet where id == 3,area)\n")
    yield "survives", r.ended, r.why()
    end = r.state("end") or [0, 1]
    yield "volumes", *close(end[:1], end[1:], 1e-9)
    return r


def simplex_adjacent_pairs_case(exe, args=()):
    """facet_knot_energy_fix must have every pair of vertices that share a facet once,
    whichever edges are listed."""
    points = {int(i): [float(x) for x in c] for i, *c in
              (l.split() for l in SIMPLEX_SOLIDS.partition("vertices\n")[2].partition("edges")[0]
               .splitlines())}
    solids = ((1, 2, 3, 4), (2, 3, 4, 5), (6, 7, 8, 9))
    head = "quantity pr info_only method facet_knot_energy_fix global\n"
    text = SIMPLEX_SOLIDS.format(head)
    before, _, rest = text.partition("edges\n")
    faces = "faces\n" + rest.partition("faces\n")[2]
    ridges = sorted({r for s in solids for r in itertools.combinations(s, 3)})
    values = {}
    with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
        for name, edges in {"some": "edges\n" + rest.partition("faces\n")[0], "none": "",
                            "all": "edges\n" + "".join(f"{i} {a} {b} {c}\n" for i, (a, b, c)
                                                       in enumerate(ridges, 1))}.items():
            model = Path(tmp) / "simplex_pairs.fe"
            model.write_text(before + edges + faces)
            r = evolver(exe, model, 'recalc\nprintf "@@ST end %.17g %.17g %.17g %.17g\\n",'
                        "pr.value,facet[1].area,facet[2].area,facet[3].area\n", args)
            yield f"survives_{name}", r.ended, r.why()
            value, *areas = r.state("end") or [0, 0, 0, 0]
            share = {v: sum(a for s, a in zip(solids, areas) if v in s)/4 for v in points}
            pairs = {p for s in solids for p in itertools.combinations(s, 2)}
            expected = 2*sum(share[v]*share[w]/math.dist(points[v], points[w])**4 for v, w in pairs)
            yield f"value_{name}", expected > 0 and abs(value/expected - 1) < 1e-10, \
                f"{value} instead of {expected}"
    return r


INERTIA = "quantity inert energy method ackerman global\n"
SPRING = "quantity spring energy method vertex_scalar_integral global\nscalar_integrand: (x^2+y^2+z^2)/2\n"


def point_text(head, *points):
    return ("string\nspace_dimension 3\n" + head + "vertices\n"
            + "".join(f"{i} {p}\n" for i, p in enumerate(points, 1)))


def inertia_spring_case(exe, head, after="", args=()):
    """A vertex with inertia on a spring must follow cos(t), wherever ackerman is declared."""
    with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
        model = Path(tmp) / "spring.fe"
        model.write_text(point_text(head, "1 0 0"))
        r = evolver(exe, model, f"quiet\n{after}m 0.001\n"
                    'print_x := { printf "%.9g ",vertex[1].x }\nprintf "@@ST end "\n'
                    '{ g 1000; print_x } 4\nprintf "\\n"\n', args)
        end = [float(x) for x in re.findall(r"(?<![\w.])-?\d\.\d+(?= )", r.out.partition("@@ST end")[2])]
    yield "survives", r.ended, r.why()
    worst = max((abs(x - math.cos(t)) for t, x in enumerate(end, 1)), default=math.inf)
    yield "follows", len(end) == 4 and worst < 2e-3, f"x is {end}"
    return r


def inertia_mass_case(exe):
    """The modulus acts as one over the mass, and vertices without the quantity have no
    inertia."""
    with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
        model = Path(tmp) / "spring.fe"
        model.write_text(point_text("quantity inert energy modulus 4 method ackerman\n" + SPRING,
                                    "1 0 0 inert", "1 0 0"))
        r = evolver(exe, model, "quiet\nm 0.001\ng 1000\n"
                    'printf "@@ST end %.17g %.17g\\n",vertex[1].x,vertex[2].x\n')
    yield "survives", r.ended, r.why()
    end = r.state("end") or [9, 9]
    yield "swings", abs(end[0] - math.cos(2)) < 3e-3, f"{end[0]} instead of cos(2)"
    yield "decays", abs(end[1] - math.exp(-1)) < 1e-3, f"{end[1]} instead of exp(-1)"
    return r


def inertia_pendulum_case(exe):
    """A pendulum let go level must swing to the other side in the right time."""
    with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
        model = Path(tmp) / "pendulum.fe"
        model.write_text(point_text(
            "constraint 1\nformula: x^2+y^2+z^2 = 1\n" + INERTIA
            + "quantity gr energy method vertex_scalar_integral global\nscalar_integrand: z\n",
            "1 0 0 constraint 1"))
        r = evolver(exe, model, "quiet\nm 0.001\n" + 'g 1854\nprintf "@@ST down %.9g %.9g\\n",'
                    'vertex[1].z,vertex[1].__x[4]\ng 1854\nprintf "@@ST end %.9g %.9g\\n",'
                    "vertex[1].x,vertex[1].z\n")
    yield "survives", r.ended, r.why()
    down, end = r.state("down") or [9, 9], r.state("end") or [9, 9]
    yield "down", abs(down[0] + 1) < 1e-3 and abs(down[1] + math.sqrt(2)) < 5e-3, f"{down}"
    yield "across", abs(end[0] + 1) < 1e-3 and abs(end[1]) < 2e-2, f"{end}"
    return r


def inertia_bubble_case(exe, setup="", args=()):
    """A bubble with inertia must keep its volume and the sum of its energies, while it
    trades one for the other."""
    show = ("{ kk := 0; foreach vertex vv do kk += (vv.__x[4]^2+vv.__x[5]^2+vv.__x[6]^2)/2;"
            ' printf "@@B %.12g %.12g %.12g\\n",total_energy,kk,body[1].volume; g 100 } 8\n')
    r = evolver(exe, SAMPLES / "cube.fe", f"r 2\n{setup}quiet\nm 0.005\ng\n" + show, args,
                prepend=INERTIA)
    yield "survives", r.ended, r.why()
    rows = [[float(x) for x in line.split()] for line in re.findall(r"@@B (.*)", r.out)]
    yield "moves", len(rows) == 8 and max(k for _, k, _ in rows) > 0.5, f"{rows}"
    worst = max((abs(e + k - 6) for e, k, _ in rows), default=math.inf)
    yield "energy", worst < 0.02, f"the sum of the energies is off by {worst:.3g}"
    worst = max((abs(v - 1) for *_, v in rows), default=math.inf)
    yield "volume", worst < 1e-6, f"the volume is off by {worst:.3g}"
    return r


def inertia_restored_case(exe):
    """When a step fails, the velocities must be restored with the positions."""
    with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
        model = Path(tmp) / "spring.fe"
        model.write_text(point_text(
            INERTIA + SPRING + "parameter wall = 100\nquantity trap energy modulus 1e-12 method "
            "vertex_scalar_integral global\nscalar_integrand: log(wall+x)\n", "1 0 0"))
        show = 'printf "@@ST {} %.17g %.17g\\n",vertex[1].x,vertex[1].__x[4]\n'
        r = evolver(exe, model, "quiet\nm 0.01\ng 50\n" + show.format("before")
                    + "wall := -vertex[1].x+1e-9\ng\n" + show.format("after"))
    yield "survives", r.ended, r.why()
    yield "fails", "ERROR" in r.out or "WARNING" in r.out, "the step did not fail"
    before = r.state("before") or [0, 0]
    yield "usable", abs(before[1]) > 0.1, f"{before}"
    yield "restored", *close(r.state("after"), before, 1e-12)
    return r


# Motions that runge_kutta must follow to fourth order: (datafile text or sample, setup,
# time, text to prepend, arguments).
POINT_ENERGY = "quantity en energy method vertex_scalar_integral global\nscalar_integrand: "
RK_MOTIONS = {
    "constraint": (point_text("constraint 1\nformula: x^2+y^2+z^2 = 1\n" + POINT_ENERGY
                              + "z+x*y\n", "1 0 0 constraint 1"), "", 0.8),
    "boundary": (point_text("boundary 1 parameters 2\nx1: cos(p1)*cos(p2)\nx2: sin(p1)*cos(p2)\n"
                            "x3: sin(p2)\n" + POINT_ENERGY + "z+x*y\n", "0.3 0.2 boundary 1"), "", 0.8),
    "parameter": (point_text("optimizing_parameter pp = 1\n" + POINT_ENERGY
                             + "(x-pp)^2+pp^4/4+y^2*pp\n", "2 1 0"), "", 0.8),
    "quantity": (point_text("quantity fq fixed = 2.5 method vertex_scalar_integral global\n"
                            "scalar_integrand: x^2+y^4+z^2\n" + POINT_ENERGY + "z+x*y\n",
                            "1 1 0.70710678118654752"), "", 0.8),
    "volume": ("cube.fe", "r 2\n", 0.08),
    "volume_threads": ("cube.fe", "r 2\n", 0.08, "", ("-p3",)),
    "normal_motion": ("cube.fe", "r 2\nnormal_motion on\n", 0.08),
    "scale_scale": ("cube.fe", "r 2\nscale_scale := 0.5\n", 0.08),
    "approx_curvature": ("cube.fe", "r 2\n", 0.004, APPROX_CURVATURE),
    "squared_gradient": ("cube.fe", "r\nhessian_normal off\nsquared_gradient on\nrecalc\n", 0.008),
}


def runge_kutta_order_case(exe, source, setup, time, prepend="", args=()):
    """Steps of half the size must come about 16 times closer, whatever guides the motion."""
    ends = []
    with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
        model = SAMPLES / source
        if "\n" in source:
            model = Path(tmp) / "point.fe"
            model.write_text(source)
        for n in (4, 8, 16):
            r = evolver(exe, model, f"{setup}runge_kutta on\nm {time/n:.17g}\ng {n}\n"
                        'printf "@@ST end "\nforeach vertex vv do printf "%.17g %.17g %.17g ",'
                        'vv.x,vv.y,vv.z\nprintf "\\n"\n', args, prepend=prepend)
            yield "survives", r.ended and "ERROR" not in r.out, r.why()
            numbers = r.out.partition("@@ST end")[2].replace("Enter command:", " ")
            ends.append([float(x) for x in re.findall(r"(?<!\S)-?\d[\d.e+-]*(?= )", numbers)])
    yield "usable", len(ends[0]) >= 3 and len({len(e) for e in ends}) == 1, f"{ends}"[:200]
    far, near = (max(abs(a - b) for a, b in zip(ends[i], ends[i + 1])) for i in (0, 1))
    yield "order", 0 < near < far/10, f"steps change the end by {far:.3g}, then {near:.3g}"
    return r


def runge_kutta_step_case(exe):
    """On a spring, one step must be the fourth-order series of exp(-t), with the force and
    the estimated change left as they were at the start, as after an ordinary step."""
    with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
        model = Path(tmp) / "spring.fe"
        model.write_text(point_text(SPRING, "1 0 0"))
        r = evolver(exe, model, "runge_kutta on\nm 0.1\ng\n"
                    'printf "@@ST end %.17g %.17g\\n",vertex[1].x,vertex[1].v_force[1]\n')
    yield "survives", r.ended, r.why()
    end = r.state("end") or [0, 0]
    yield "step", *close(end[:1], [1 - 0.1 + 0.1**2/2 - 0.1**3/6 + 0.1**4/24], 1e-12)
    yield "force", *close(end[1:], [-1.0], 1e-12)
    return r


def runge_kutta_restored_case(exe):
    """An error in the middle of a step must restore the surface and keep the scale."""
    with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
        model = Path(tmp) / "spring.fe"
        model.write_text(point_text(
            SPRING + "parameter wall = 100\nquantity trap energy modulus 1e-12 method "
            "vertex_scalar_integral global\nscalar_integrand: log(wall+x)\n", "1 0 0"))
        show = 'printf "@@ST {} %.17g %.17g\\n",vertex[1].x,scale\n'
        r = evolver(exe, model, "runge_kutta on\nm 0.1\ng\n" + show.format("before")
                    + "wall := -vertex[1].x+1e-9\ng\n" + show.format("after")
                    + "wall := 100\ng\n" + show.format("later"))
    yield "survives", r.ended, r.why()
    yield "fails", "ERROR" in r.out, "the step did not fail"
    before, later = r.state("before") or [0, 0], r.state("later") or [9, 9]
    yield "restored", *close(r.state("after"), before, 1e-12)
    yield "later_g_works", later[0] < before[0] and later[1] == before[1], f"{before} to {later}"
    return r


def bouzidi_refused_case(exe):
    """bouzidi was only a framework that gave 1 for every facet, which must be said."""
    r = evolver(exe, SAMPLES / "cube.fe", "recalc\n",
                prepend="quantity qq info_only method bouzidi global\n")
    yield "survives", r.ended or "ERROR 6120" in r.out, r.why()
    yield "refused", "ERROR 6120" in r.out, r.out[-300:]
    return r


SIMPLEX_EDGES = """simplex_representation
space_dimension 4
surface_dimension 3
{}vertices
1 0 0.1 0 0.2
2 1 0 0 0
3 0 1 0.2 0.1
4 0.1 0.2 1 0.3
edges
1 1 2 3
2 1 4 2
3 2 4 3
4 1 3 4
faces
1 1 2 3 4
"""


def simplex_edges_case(exe):
    """The edges of simplices must keep all their vertices when read, refined and dumped."""
    with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
        model, dumps = Path(tmp) / "simplex_edges.fe", {}
        model.write_text(SIMPLEX_EDGES.format(""))
        names = {k: Path(tmp) / f"{k}.dmp" for k in ("read", "refined")}
        r = evolver(exe, model, f'dump "{names["read"]}"\nr\ndump "{names["refined"]}"\n')
        for name, path in names.items():
            text = path.read_text() if path.exists() else ""
            part = re.search(r"^edges *\n(.*?)^faces", text, re.M | re.S)
            dumps[name] = [line.split()[1:4] for line in part[1].splitlines()
                           if line.strip()] if part else []
    yield "survives", r.ended, r.why()
    yield ("read", dumps["read"] == ["1 2 3".split(), "1 4 2".split(), "2 4 3".split(),
                                     "1 3 4".split()], f"{dumps['read']}")
    yield ("refined", len(dumps["refined"]) == 16
           and all(len(set(e)) == 3 for e in dumps["refined"]), f"{dumps['refined']}")
    return r


# The integrand is a vector in the plane and a pair of vectors in space. With a tangent,
# their determinant is the same as a scalar product with one vector.
K_VECTORS = {2: ("q1: x*y+1\nq2: x^2-y\n", "q1: x^2-y\nq2: -(x*y+1)\n"),
             3: ("q1: x*y\nq2: z+1\nq3: x^2\nq4: y\nq5: x*z\nq6: 2+y\n",
                 "q1: (z+1)*(2+y)-x^3*z\nq2: x^2*y-x*y*(2+y)\nq3: x^2*y*z-(z+1)*y\n")}
K_VECTOR_MODELS = {  # name: (space dimension, head, elements)
    "string_2d": (2, "string\nspace_dimension 2\n", """vertices
1 0.1 0.2
2 -0.3 0.4
3 -0.2 -0.3
edges
1 1 2
2 2 3 orientation -1
3 3 1
"""),
    "string_3d": (3, "string\nspace_dimension 3\n", """vertices
1 0.1 0.2 0
2 -0.3 0.4 0.1
3 -0.2 -0.3 0
4 0.4 -0.1 0.2
edges
1 1 2
2 2 3 orientation -1
3 3 4
4 4 1
5 1 3
"""),
}
K_VECTOR_MODELS["film"] = (3, "", K_VECTOR_MODELS["string_3d"][2]
                           + "faces\n1 1 2 -5\n2 5 3 4\n")


def edge_k_vector_case(exe, name, setup, args=()):
    """edge_k_vector_integral must give the same as edge_vector_integral with the
    corresponding integrand: values, forces and Hessian."""
    dimension, head, elements = K_VECTOR_MODELS[name]
    show = ('recalc\nprintf "@@ST {} %.17g %.17g %.17g\\n",pr.value,total_energy,'
            "sum(vertex,x+2*y)\n").format
    runs = []
    for method, order, vectors in zip(("edge_k_vector_integral", "edge_vector_integral"),
                                      ("k_vector_order 1\n", ""), K_VECTORS[dimension]):
        with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
            model = Path(tmp) / "edge_k_vector.fe"
            model.write_text(f"{head}quantity pr energy method {method} global\n{order}"
                             f"vector_integrand:\n{vectors}{elements}")
            r = evolver(exe, model, f"{setup}r\n{show('start')}m 0.01\ng 2\n{show('moved')}"
                        f"eigenprobe 0.5\nhessian_seek\n{show('seek')}", args)
        yield f"{method}_survives", r.ended, r.why()
        runs.append(r)
    k, plain = runs
    start, moved = (plain.state(step) or [0, 0, 0] for step in ("start", "moved"))
    yield "reference_usable", abs(start[0]) > 0.01 and moved != start, f"{start}, {moved}"
    for step in ("start", "moved", "seek"):
        yield step, *close(k.state(step), plain.state(step), 1e-6 if step == "seek" else 1e-9)
    counts = [re.findall(r"Eigencounts: *(.*?)\s*$", r.out, re.M) for r in runs]
    yield "eigencounts", len(counts[0]) == 1 and counts[0] == counts[1], f"{counts}"
    return k


SIMPLEX_K_VECTOR = """quantity pr energy method {} global
k_vector_order 2
vector_integrand:
q1: x1
q2: 1+x2
q3: x3*x1
q4: 2
q5: x4
q6: 0
q7: 1
q8: x2
"""


def simplex_edge_k_vector_case(exe, setup, args=()):
    """On the edges of a 3D simplex, edge_k_vector_integral must give the same as
    simplex_k_vector_integral on a surface of the same triangles, with forces and Hessian to
    match."""
    show = 'recalc\nprintf "@@ST {} %.17g\\n",pr.value\n'.format
    h = 1e-5
    with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
        model = Path(tmp) / "simplex_edge_k.fe"
        model.write_text(SIMPLEX_EDGES.format(SIMPLEX_K_VECTOR.format("edge_k_vector_integral")))
        r = evolver(exe, model, f"{setup}set facet tension 0\n{show('value')}"
                    "m 1e-7\nx0 := vertex[3].y\ng\n"
                    'printf "@@ST force %.17g\\n",(vertex[3].y-x0)*1e7\n'
                    f"vertex[3].y := x0+{h}\n{show('up')}vertex[3].y := x0-{h}\n{show('down')}"
                    + ("" if "lagrange" in setup else
                       "eigenprobe 0.3\nhessian_diff on\neigenprobe 0.3\nhessian_diff off\n"),
                    args)
        faces = Path(tmp) / "simplex_face_k.fe"
        text = SIMPLEX_EDGES.format(SIMPLEX_K_VECTOR.format("simplex_k_vector_integral"))
        faces.write_text(text.split("faces")[0].replace("edges\n", "faces\n")
                         .replace("surface_dimension 3", "surface_dimension 2"))
        expected = evolver(exe, faces, setup + show("value"), args)
    yield "survives", r.ended, r.why()
    yield "faces_survive", expected.ended, expected.why()
    value = expected.state("value") or [0]
    yield "reference_usable", abs(value[0]) > 0.1, f"{value}"
    yield "value", *close(r.state("value"), value, 1e-9)
    up, down = (r.state(step) or [0] for step in ("up", "down"))
    numeric = (down[0] - up[0]) / (2 * h)
    yield "force", abs(numeric) > 0.01 and close(r.state("force"), [numeric], 1e-3)[0], (
        f"{r.state('force')}, energy change gives {numeric}")
    if "lagrange" not in setup:
        counts = re.findall(r"Eigencounts: *(.*?)\s*$", r.out, re.M)
        yield "hessian", len(counts) == 2 and counts[0] == counts[1], f"{counts}"
    return r


def simplex_edges_lagrange_case(exe):
    """Simplex models with edges must convert to the Lagrange model and back."""
    with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
        model, dump = Path(tmp) / "simplex_edges.fe", Path(tmp) / "lagrange.dmp"
        model.write_text(SIMPLEX_EDGES.format(""))
        r = evolver(exe, model, f'lagrange 3\ndump "{dump}"\nlagrange 1\nrecalc\n'
                    'printf "@@ST back %.17g %d\\n",total_area,vertex_count\n')
        text = dump.read_text() if dump.exists() else ""
        plain = evolver(exe, model,
                        'recalc\nprintf "@@ST back %.17g %d\\n",total_area,vertex_count\n')
    yield "survives", r.ended, r.why()
    yield "no_error", "ERROR" not in r.out, r.out[-300:]
    part = re.search(r"^edges *\n(.*?)^faces", text, re.M | re.S)
    edges = [line.split()[1:11] for line in part[1].splitlines() if line.strip()] if part else []
    yield "edges", len(edges) == 4 and all(len(set(e)) == 10 for e in edges), f"{edges}"
    yield "shared", len(set(sum(edges, []))) == 20, f"{edges}"
    yield "back", *close(r.state("back"), plain.state("back"), 1e-9)
    return r


def k_vector_order_case(exe, method, order):
    """An order other than the dimension of the elements must be refused."""
    count = (3 - order) * 3
    with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
        model = Path(tmp) / "k_vector_order.fe"
        model.write_text(f"quantity pr energy method {method} global\nk_vector_order {order}\n"
                         "vector_integrand:\n" + "".join(f"q{i + 1}: {i}+x\n" for i in range(count))
                         + "vertices\n1 0 0 0\n2 1 0 0\n3 0 1 0.3\nedges\n1 1 2\n2 2 3\n3 3 1\n"
                         "faces\n1 1 2 3\n")
        r = evolver(exe, model, "recalc\n")
    right = order == (1 if method.startswith("edge") else 2)
    yield "survives", r.ended, r.why()
    yield ("accepted" if right else "refused"), ("ERROR 6111" in r.out) != right, r.out[:300]
    return r


def simplex_order_case(exe, setup, order, args=()):
    """Changing the Lagrange order of a simplex model in steps must give the same as going
    there from the linear model, with the totals up to date at once."""
    show = ('printf "@@ST {} %.17g %.17g\\n",total_energy,sum(vertex,x+2*y+3*z)\n').format
    runs = []
    for first in (setup, ""):
        with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
            model = Path(tmp) / "simplex_order.fe"
            model.write_text("simplex_representation\nspace_dimension 4\nsurface_dimension 3\n"
                             + SIMPLEX_PAIR)
            r = evolver(exe, model, f"{first}lagrange {order}\n{show('start')}recalc\n"
                        f"{show('recalc')}m 0.01\ng 3\n{show('moved')}", args)
        runs.append(r)
    r, direct = runs
    yield "survives", r.ended, r.why()
    yield "up_to_date", *close(r.state("start"), r.state("recalc"), 1e-12)
    start, moved = (direct.state(k) or [0, 0] for k in ("start", "moved"))
    yield "reference_usable", abs(start[0] - moved[0]) > 1e-3, f"{start}, {moved}"
    for step in ("start", "moved"):
        yield step, *close(r.state(step), direct.state(step), 1e-9)
    return r


def simplex_normal_case(exe, order):
    """Vertex normals in the Lagrange simplex model must be exact for a surface that the
    model can represent: the graph of a polynomial of the same order."""
    f, gradient = {2: ("vv.x1^2+vv.x1*vv.x2-2*vv.x3^2+vv.x3",
                       ("2*vv.x1+vv.x2", "vv.x1", "1-4*vv.x3")),
                   3: ("vv.x1^3+vv.x1*vv.x2-2*vv.x3^2*vv.x2+vv.x3",
                       ("3*vv.x1^2+vv.x2", "vv.x1-2*vv.x3^2", "1-4*vv.x3*vv.x2"))}[order]
    with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
        model = Path(tmp) / "simplex_normal.fe"
        model.write_text("simplex_representation\nspace_dimension 4\nsurface_dimension 3\n"
                         + SIMPLEX_PAIR)
        r = evolver(exe, model, f"lagrange {order}\nforeach vertex vv do vv.x4 := {f}\nrecalc\n"
                    "foreach vertex vv do {\n" + "".join(
                        f"slope{i} := {g};\n" for i, g in enumerate(gradient, 1))
                    + "along := vv.vertexnormal[4]"
                    + "".join(f"-vv.vertexnormal[{i}]*slope{i}" for i in (1, 2, 3))
                    + ';\nprintf "@@N %.12f\\n",'
                    "abs(along)/sqrt(1+slope1^2+slope2^2+slope3^2)}\n"
                    "eigenprobe 0.3\nhessian_seek\n")
    yield "survives", r.ended, r.why()
    cosines = [float(c) for c in re.findall(r"@@N (\S+)", r.out)]
    yield ("normals", len(cosines) == (14 if order == 2 else 30)
           and max(abs(c - 1) for c in cosines) < 1e-9, f"{cosines}")
    yield "eigenprobe", "Eigencounts" in r.out, r.out[-300:]
    return r


def simplex_quadratic_refused_case(exe, head, commands):
    """There is no quadratic simplex model, and asking for it must leave the old model."""
    with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
        model = Path(tmp) / "simplex_quadratic.fe"
        model.write_text(head + "space_dimension 4\nsurface_dimension 3\n" + SIMPLEX_PAIR)
        r = evolver(exe, model, commands and 'printf "@@ST before %.17g\\n",total_energy\n'
                    + commands + 'recalc\nprintf "@@ST after %.17g\\n",total_energy\ng\n')
    yield "survives", r.ended, r.why()
    yield "refused", "ERROR 6113" in r.out, r.out[:300]
    if commands:
        yield "unchanged", *close(r.state("after"), r.state("before"), 1e-9)
    return r


def simplex_fixed_case(exe, setup, count, fixed, edges=""):
    """New Lagrange points of simplices must be fixed if they lie between fixed corners, so
    that the surface keeps its boundary."""
    show = ("foreach vertex vv where vv.id > 5 do "
            'printf "@@{} %d %d %.12f %.12f %.12f %.12f\\n",'
            "vv.id,vv.fixed,vv.x1,vv.x2,vv.x3,vv.x4\n").format
    with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
        model = Path(tmp) / "simplex_fixed.fe"
        model.write_text("simplex_representation\nspace_dimension 4\nsurface_dimension 3\n"
                         + SIMPLEX_PAIR.replace("faces", edges + "faces"))
        r = evolver(exe, model, f"{setup}{show('A')}g 10\n{show('B')}"
                    'printf "@@ST energy %.17g\\n",total_energy\n')
    before, after = (dict(re.findall(rf"@@{k} (\d+) (.*)", r.out)) for k in "AB")
    yield "survives", r.ended, r.why()
    held = [k for k, v in before.items() if v[0] == "1"]
    yield ("fixed", (len(before), len(held)) == (count, fixed),
           f"{len(held)} of {len(before)} new points fixed, expected {fixed} of {count}")
    moved = [k for k in before if before[k] != after.get(k)]
    yield ("boundary_still", len(moved) == count - fixed and not set(moved) & set(held),
           f"moved: {moved}")
    return r


SIMPLEX_CONSTRAINED = """simplex_representation
space_dimension 4
surface_dimension 3
constraint 1
formula: x4 = 0.1*x1
constraint 2
formula: x1^2+x2^2+x3^2 = 1
vertices
1 0 0 0 0 constraint 1
2 1 0 0 0.1 constraints 1 2
3 0 1 0 0 constraints 1 2
4 0 0 1 0.2 constraint 2
5 -1 0.2 0.1 0.3 fixed
edges
1 2 3 5
faces
1 1 2 3 4
2 1 3 5 4
"""


def simplex_constraint_case(exe, order):
    """New Lagrange points of simplices must be on the constraints that the corners around
    them share, as when refining, and stay on them."""
    show = ("foreach vertex vv do "
            'printf "@@{} %d %d %.12f %.12f %.12f %.12f\\n",vv.on_constraint 1,'
            "vv.on_constraint 2,vv.x1,vv.x2,vv.x3,vv.x4\n").format
    with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
        model = Path(tmp) / "simplex_constraint.fe"
        model.write_text(SIMPLEX_CONSTRAINED)
        r = evolver(exe, model, f"lagrange {order}\n{show('A')}m 0.01\ng 5\n{show('B')}")
        refined = evolver(exe, model, f"r\n{show('A')}")
    yield "survives", r.ended, r.why()
    start, end, linear = ([[float(x) for x in line.split()] for line in
                           re.findall(rf"@@{k} (.*)", out)]
                          for k, out in (("A", r.out), ("B", r.out), ("A", refined.out)))
    if order == 2:  # its points are those of the refined linear surface
        yield "as_refined", len(start) > 5 and sorted(start) == sorted(linear), f"{start}"
    else:
        # order 3: corners, then points on edges 1-2 1-3, 2-4 3-4, 2-3, and centers of faces
        found = [sum(v[:2] == k for v in start) for k in ([1, 0], [0, 1], [1, 1])]
        yield "constrained", found == [1 + 4 + 1, 1 + 4 + 1, 2 + 2], f"{found}"
    off = [v for v in start + end if v[0] and abs(v[5] - 0.1*v[2]) > 1e-6
           or v[1] and abs(v[2]**2 + v[3]**2 + v[4]**2 - 1) > 1e-6]
    yield "on_constraints", len(end) == len(start) > 5 and not off, f"{off}"
    yield "moved", start != end, "g moved nothing"
    return r


KNOT_POINTS = ((0.1, 0, 0), (1, 0.2, 0.1), (1.3, 1.1, -0.2), (0.4, 1.6, 0.3), (-0.7, 1.2, 0.5),
               (-0.9, 0.3, -0.3))
# Here edge 1 points straight at the middle of edge 3. By rounding, the square of the cosine
# of the angle between that line and the normal plane of edge 1 is negative.
KNOT_AIMED = ((0, 0, 0), (0.8, 0.8, 0.8), (1.4, 2.4, 2.9), (3.4, 2.4, 1.9), (1, 3, 1),
              (0, 1.5, 0.3))
KNOT_CURVES = {  # edges between the same six points
    "closed": "1 2, 2 3, 3 4, 4 5, 5 6, 6 1",
    "link": "1 2, 2 3, 3 1, 4 5, 5 6, 6 4",
    "open": "1 2, 2 3, 3 4, 4 5, 5 6",
    "branched": "1 2, 2 3, 3 4, 4 5, 5 1, 1 6, 6 3",
    "star": "1 2, 1 3, 4 1, 1 5, 1 6",
    "alone": "1 2, 2 3, 3 4, 4 5, 5 1",  # and a vertex without edges
}


def arc_plane(dim):
    """Two orthonormal vectors that span a plane tilted against every axis."""
    if dim == 2:
        return (1, 0), (0, 1)
    u = [0.6, 0.48, 0.64, 0.0][:dim]
    v = [-0.48, 0.8, -0.0, 0.36][:dim]
    v = [b - sum(p*q for p, q in zip(u, v))*a for a, b in zip(u, v)]
    n = math.hypot(*u), math.hypot(*v)
    return [a/n[0] for a in u], [b/n[1] for b in v]


def arc_file(path, dim, points, head=""):
    path.write_text(
        f'string\nspace_dimension {dim}\nlength_method_name "circular_arc_length"\n{head}vertices\n'
        + "".join(f"{i} {' '.join(f'{c:.17g}' for c in p)}{' spring' if head else ''}\n"
                  for i, p in enumerate(points, 1))
        + "edges\n" + "".join(f"{i} {i} {i % len(points) + 1}\n" for i in range(1, len(points) + 1)))


def circular_arc_circle_case(exe, dim):
    """The unit circle made of six circular arcs must have length 2 pi in any plane, also with
    the midpoints off the middle of their arcs, and the midpoints must move to the middle."""
    e1, e2 = arc_plane(dim)
    at = lambda a: [math.cos(a)*p + math.sin(a)*q for p, q in zip(e1, e2)]
    coords = ("x", "y", "z", "x4")[:dim]
    dot = lambda e: "+".join(f"{c!r}*vv.{x}" for c, x in zip(e, coords))
    # Evolver cuts long input lines, so statements go on separate lines.
    script = ("M 2\nforeach vertex vv where mid_edge do {\n"
              f"  phi := atan2({dot(e2)},\n    {dot(e1)}) + 0.2;\n"
              + "".join(f"  vv.{c} := {p!r}*cos(phi) + {q!r}*sin(phi);\n"
                        for c, p, q in zip(coords, e1, e2)) + "}\n")
    script += ('recalc\nrecalc\nprintf "@@ST end %.17g\\n",total_length\n'
               "foreach vertex vv where mid_edge do {\n"
               "  tt := vv.edge[1].vertex[1].id;\n  hh := vv.edge[1].vertex[2].id;\n"
               '  printf "@@ST mid %.17g %.17g\\n",\n'
               + "+".join(f"(vv.{c}-vertex[tt].{c})^2" for c in coords) + ",\n"
               + "+".join(f"(vv.{c}-vertex[hh].{c})^2" for c in coords) + "\n}\n")
    with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
        model = Path(tmp) / "arc.fe"
        arc_file(model, dim, [at(2*math.pi*i/6) for i in range(6)])
        r = evolver(exe, model, script)
    yield "survives", r.ended, r.why()
    yield "length", *close(r.state("end"), [2*math.pi], 1e-12)
    mids = [[float(x) for x in m.split()] for m in re.findall(r"@@ST mid (.*)", r.out)]
    worst = max((abs(a - b) for a, b in mids), default=math.inf)
    yield "middle", len(mids) == 6 and worst < 1e-12, f"{len(mids)} midpoints, off by {worst:.3g}"
    return r


def circular_arc_forces_case(exe, dim):
    """The forces of circular_arc_length must be the slope of its energy on a curve that is
    not in a plane. Evaluating the energy moves the midpoints to the middle of their arcs, so
    all coordinates are put back before each step."""
    h = 1e-5
    points = [(1, 0, 0.3, 0.2), (0.5, 0.9, -0.2, 0.1), (-0.6, 0.8, 0.4, -0.3),
              (-1.1, -0.1, -0.3, 0.2), (-0.4, -0.9, 0.2, 0.1), (0.6, -0.8, -0.1, -0.2)]
    coords = ("x", "y", "z", "x4")[:dim]
    script = ("M 2\nforeach vertex vv where mid_edge do { vv.x += 0.07*sin(3*vv.id); "
              "vv.y += 0.05*cos(2*vv.id)" + ("; vv.z += 0.06*sin(5*vv.id)" if dim > 2 else "")
              + " }\nrecalc\ndefine sv real[20][4]\n"
              "procedure rest() { foreach vertex vv do {\n"
              + "".join(f"  vv.{c} := sv[vv.id][{k + 1}];\n" for k, c in enumerate(coords)) + "} }\n"
              "foreach vertex vv do {\n"
              + "".join(f"  sv[vv.id][{k + 1}] := vv.{c};\n" for k, c in enumerate(coords)) + "}\n"
              "m 0\ng\nrest()\nforeach vertex vv do printf \"@@F" + " %.12g"*dim + "\\n\",\n"
              + ",".join(f"vv.v_force[{k + 1}]" for k in range(dim)) + "\n")
    for v in range(1, 13):
        for c in coords:
            script += (f"rest()\nvertex[{v}].{c} += {h}\nrecalc\nup := total_energy\n"
                       f"rest()\nvertex[{v}].{c} -= {h}\nrecalc\n"
                       f'printf "@@N %.12g\\n",(total_energy-up)/2/{h}\n')
    with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
        model = Path(tmp) / "arc.fe"
        arc_file(model, dim, [p[:dim] for p in points])
        r = evolver(exe, model, script)
    yield "survives", r.ended, r.why()
    forces = [float(x) for line in re.findall(r"@@F (.*)", r.out) for x in line.split()]
    slopes = [float(x) for x in re.findall(r"@@N (.*)", r.out)]
    yield "usable", len(forces) == len(slopes) == 12*dim and max(map(abs, slopes)) > 0.1, f"{slopes}"
    worst = max((abs(a - b) for a, b in zip(forces, slopes)), default=math.inf)
    yield "forces", worst < 1e-7, f"a force differs from the slope of the energy by {worst:.3g}"
    return r


def circular_arc_turned_case(exe):
    """A curve in the plane, with a spring that pulls its vertices toward the unit circle,
    must go through the same energies under g and hessian when it is turned into a tilted
    plane in space. That checks the hessian of circular_arc_length too."""
    points = [(1.1, 0), (0.5, 0.9), (-0.6, 0.8), (-1.1, -0.1), (-0.4, -0.9), (0.6, -0.8)]
    script = ('M 2\nrecalc\nprintf "@@ST start %.15g\\n",total_energy\ng 3\n'
              'printf "@@ST g %.15g\\n",total_energy\n'
              + "".join(f'hessian\nprintf "@@ST h{i} %.15g\\n",total_energy\n' for i in range(3)))
    runs = []
    for dim in (2, 3):
        e1, e2 = arc_plane(dim)
        r2 = "x^2+y^2" + "+z^2"*(dim == 3)
        with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
            model = Path(tmp) / "arc.fe"
            arc_file(model, dim, [[a*p + b*q for p, q in zip(e1, e2)] for a, b in points],
                     "quantity spring energy method vertex_scalar_integral\n"
                     f"scalar_integrand: 3*({r2}-1)^2\n")
            runs.append(evolver(exe, model, script))
    yield "survives", all(r.ended for r in runs), runs[0].why() + runs[1].why()
    for step in ("start", "g", "h0", "h1", "h2"):
        yield step, *close(runs[1].state(step), runs[0].state(step), 1e-10)
    return runs[1]


def plane_sheet(dim, head):
    """Two four-sided facets, flat, in the plane z = 0; with no tension, so that squared mean
    curvature is the only energy."""
    points = [(0, 0), (1, 0), (1.1, 1), (0, 1), (2, 0.1), (2.1, 1.1)]
    return (f"{head}space_dimension {dim}\nvertices\n"
            + "".join(f"{i} {x} {y}{' 0' * (dim - 2)}\n" for i, (x, y) in enumerate(points, 1))
            + "edges\n1 1 2\n2 2 3\n3 3 4\n4 4 1\n5 2 5\n6 5 6\n7 6 3\n"
            "faces\n1 1 2 3 4 tension 0\n2 5 6 7 -2 tension 0\n")


PLANE_CURVATURE = {  # how squared mean curvature is asked for, and Evolver's options
    "quantity": ("quantity sq energy method sq_mean_curvature global\n", ()),
    "builtin": ("square_curvature 1\n", ()),
    "builtin_q": ("square_curvature 1\n", ("-q",)),
}
PLANE_SHIFT = "foreach vertex vv do { vv.x += .015*sin(7*vv.id+1); vv.y += .015*sin(11*vv.id+2) }\n"


# What needs the normal of a surface: text for the datafile, or a command and the command
# that undoes it; and the error that refuses it in the plane.
PLANE_NORMAL_NEEDS = {
    "h_zero": ("parameter h_zero = 0.1\n", None, "6116"),
    "h_zero_attr": ("define vertex attribute h_zero real\n", None, "6116"),
    "self_similar": ("", ("self_similar on", "self_similar off"), "6116"),
    "effective_area": ("effective_area\n", None, "2051"),
    "normal_curvature": ("normal_curvature\n", None, "2052"),
    "effective_area_on": ("", ("effective_area on", ""), "2051"),
}


def plane_curvature_refused_case(exe, form, way):
    """In the plane a surface has no normal, so what needs it (h_zero and self_similar for
    (H - H_0)^2, effective_area and normal_curvature) must be refused with an error, not give
    nan or numbers that depend on memory left over."""
    head, args = PLANE_CURVATURE[form]
    text, command, error = PLANE_NORMAL_NEEDS[way]
    show = 'printf "@@ST {} %.17g\\n",total_energy\n'.format
    script = PLANE_SHIFT + "recalc\n" + show("start")
    if command:
        script += (mark("ON") + command[0] + "\nrecalc\n" + mark("ONEND")
                   + command[1] + "\nrecalc\n" + show("back"))
    with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
        model = Path(tmp) / "sheet.fe"
        model.write_text(plane_sheet(2, head + text))
        r = evolver(exe, model, script, args)
    yield "survives", r.ended or f"ERROR {error}" in r.out, r.why()
    yield "no_nan", not re.search(r"(?i)\bnan\b", r.out), "nan in the output"
    if command:
        yield "refused", f"ERROR {error}" in r.between("ON", "ONEND"), r.between("ON", "ONEND")
        yield "back", *close(r.state("back"), r.state("start"), 1e-12)
    else:
        yield "refused", f"ERROR {error}" in r.out, f"no ERROR {error}"
    return r


def plane_string_effective_area_case(exe):
    """A string in the plane keeps effective_area, which needs no normal there."""
    with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
        model = Path(tmp) / "string.fe"
        model.write_text("string\nspace_dimension 2\neffective_area\nvertices\n1 0 0\n2 1 0.2\n"
                         "3 0.5 1\nedges\n1 1 2\n2 2 3\n3 3 1\nfaces\n1 1 2 3\n"
                         "bodies\n1 1 volume 0.5\n")
        r = evolver(exe, model, 'area_normalization\ng 3\nprintf "@@ST end %.17g\\n",'
                    "total_energy\n")
    yield "survives", r.ended, r.why()
    yield "loads", "ERROR" not in r.out, r.out[-300:]
    end = r.state("end")
    yield "evolves", bool(end) and 0 < end[0] < 3.3, f"{end}"
    return r


def plane_curvature_case(exe, form):
    """Without h_zero, squared mean curvature works in the plane, and must give the same energy
    and forces as the same sheet in space."""
    head, args = PLANE_CURVATURE[form]
    script = (PLANE_SHIFT + 'recalc\nprintf "@@ST end %.17g\\n",total_energy\nm 0\ng\n'
              'foreach vertex vv do printf "@@F %.12g %.12g\\n",vv.v_force[1],vv.v_force[2]\n')
    runs = []
    for dim in (2, 3):
        with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
            model = Path(tmp) / "sheet.fe"
            model.write_text(plane_sheet(dim, head))
            runs.append(evolver(exe, model, script, args))
    yield "survives", all(r.ended for r in runs), runs[0].why() + runs[1].why()
    plane, space = (r.state("end") for r in runs)
    yield "usable", bool(plane) and math.isfinite(plane[0]) and plane[0] > 0.1, f"{plane}"
    yield "energy", *close(plane, space, 1e-12)
    forces = [[float(x) for line in re.findall(r"@@F (.*)", r.out) for x in line.split()]
              for r in runs]
    worst = max((abs(a - b) for a, b in zip(*forces)), default=math.inf)
    yield "forces", len(forces[0]) == len(forces[1]) > 0 and worst < 1e-9, \
        f"forces differ by {worst:.3g}"
    return runs[0]


def curvature_toggle_case(exe, toggle, how):
    """normal_curvature and effective_area must change square_curvature the same way in named
    quantities, after convert_to_quantities or with -q, as in the built-in calculation,
    whether they are set in the datafile or by their commands."""
    points = [(0, 0, 0), (1, 0, 0.2), (1.1, 1, 0), (0, 1, 0.1), (2, 0.1, -0.1), (2.1, 1.1, 0.3)]
    text = ("square_curvature 1\nvertices\n"
            + "".join(f"{i} {x} {y} {z}\n" for i, (x, y, z) in enumerate(points, 1))
            + "edges\n1 1 2\n2 2 3\n3 3 4\n4 4 1\n5 2 5\n6 5 6\n7 6 3\n"
            "faces\n1 1 2 3 4 tension 0\n2 5 6 7 -2 tension 0\n")
    show = ('recalc\nprintf "@@ST end %.17g\\n",total_energy\nm 0\ng\n'
            'foreach vertex vv do printf "@@F %.15g %.15g %.15g\\n",'
            "vv.v_force[1],vv.v_force[2],vv.v_force[3]\n")
    ways = {"plain": ("", "", ()), "builtin": ("", "", ()),
            "converted": ("", "convert_to_quantities\n", ()), "q": ("", "", ("-q",))}
    runs = {}
    for name, (_, start, args) in ways.items():
        head = "" if name == "plain" or how == "command" else toggle + "\n"
        command = "" if name == "plain" or how == "keyword" else toggle + " on\n"
        with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
            model = Path(tmp) / "sheet.fe"
            model.write_text(head + text)
            runs[name] = evolver(exe, model, start + command + show, args)
    yield "survives", all(r.ended for r in runs.values()), "".join(r.why() for r in runs.values())
    forces = {k: [float(x) for line in re.findall(r"@@F (.*)", r.out) for x in line.split()]
              for k, r in runs.items()}
    builtin = runs["builtin"].state("end")
    yield "changes", diff(builtin, runs["plain"].state("end")) > 0.01, (
        f"{builtin} with {toggle}, {runs['plain'].state('end')} without")
    for name in ("converted", "q"):
        yield f"{name}_energy", *close(runs[name].state("end"), builtin, 1e-9)
        scale = max(map(abs, forces["builtin"]), default=1)
        worst = max((abs(a - b) for a, b in zip(forces[name], forces["builtin"])), default=math.inf)
        yield (f"{name}_forces", len(forces[name]) == len(forces["builtin"]) > 0
               and worst <= 1e-9*scale, f"forces differ by {worst:.3g}")
    return runs["q"]


def bipyramid(n=12, dim=3, head=""):
    """A closed surface: n triangles around each of two apexes, which so have n neighbors.
    In four dimensions it is turned in the z-w plane."""
    c, s = math.cos(0.6), math.sin(0.6)
    points = ([(2*math.cos(2*math.pi*i/n), 2*math.sin(2*math.pi*i/n), 0.3*math.sin(3*i))
               for i in range(n)] + [(0.1, 0.2, 1.5), (-0.1, 0, -1.5)])
    if dim == 4:
        points = [(x, y, z*c, z*s) for x, y, z in points]
    faces = []
    for i in range(n):
        j = (i + 1) % n
        faces.append(f"{i + 1} {n + 1 + j} {-(n + 1 + i)}")
        faces.append(f"{-(i + 1)} {2*n + 1 + i} {-(2*n + 1 + j)}")
    edges = ([(i + 1, (i + 1) % n + 1) for i in range(n)] + [(i + 1, n + 1) for i in range(n)]
             + [(i + 1, n + 2) for i in range(n)])
    return (f"space_dimension {dim}\n{head}vertices\n"
            + "".join(f"{i} {' '.join(f'{c:.17g}' for c in p)}\n" for i, p in enumerate(points, 1))
            + "edges\n" + "".join(f"{i} {a} {b}\n" for i, (a, b) in enumerate(edges, 1))
            + "faces\n" + "".join(f"{i} {f} tension 0\n" for i, f in enumerate(faces, 1)))


def levine_forces_case(exe):
    """The forces of levine_energy must be the slope of its energy, also at vertices with more
    neighbors than its arrays for a vertex star held."""
    h = 1e-6
    script = ('m 0\ng\nforeach vertex vv do printf "@@F %.12g %.12g %.12g\\n",'
              "vv.v_force[1],vv.v_force[2],vv.v_force[3]\n")
    vertices = (1, 2, 13, 14)  # two on the equator and both apexes
    for v in vertices:
        for c in "xyz":
            script += (f"old := vertex[{v}].{c}\nvertex[{v}].{c} := old+{h}\nrecalc\n"
                       f"up := total_energy\nvertex[{v}].{c} := old-{h}\nrecalc\n"
                       f'printf "@@N {v} %.12g\\n",(total_energy-up)/2/{h}\n'
                       f"vertex[{v}].{c} := old\n")
    with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
        model = Path(tmp) / "bipyramid.fe"
        model.write_text(bipyramid(head="parameter levine_t = 0.1\n"
                                   "quantity lev energy method levine_energy global\n"))
        r = evolver(exe, model, script)
    yield "survives", r.ended, r.why()
    forces = [[float(x) for x in line.split()] for line in re.findall(r"@@F (.*)", r.out)]
    picked = [f for v in vertices for f in (forces[v - 1] if len(forces) >= v else [math.nan]*3)]
    slopes = [float(x.split()[1]) for x in re.findall(r"@@N (.*)", r.out)]
    yield "usable", len(slopes) == 12 and max(map(abs, slopes)) > 1e-3, f"{slopes}"
    worst = max((abs(a - b) for a, b in zip(picked, slopes)), default=math.inf)
    yield "forces", worst < 1e-7 and math.isfinite(worst), (
        f"a force differs from the slope of the energy by {worst:.3g}")
    return r


def levine_sphere_case(exe):
    """On a sphere the principal curvatures are equal, so levine_energy is levine_t times the
    total Gauss curvature, 4 pi."""
    with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
        model = Path(tmp) / "sphere.fe"
        model.write_text("parameter levine_t = 0.1\n"
                         "quantity lev info_only method levine_energy global\n"
                         + bipyramid(n=6).replace("space_dimension 3\n", ""))
        r = evolver(exe, model, "r 3\nforeach vertex vv do {\n  rr := sqrt(vv.x^2+vv.y^2+vv.z^2);\n"
                    "  vv.x := 2*vv.x/rr; vv.y := 2*vv.y/rr; vv.z := 2*vv.z/rr\n}\nrecalc\n"
                    'printf "@@ST end %.17g\\n",lev.value\n')
    yield "survives", r.ended, r.why()
    yield "value", *close(r.state("end"), [0.4*math.pi], 0.01)
    return r


def levine_space_case(exe):
    """levine_energy takes the normal from x, y and z, so it must refuse other dimensions."""
    with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
        model = Path(tmp) / "bipyramid.fe"
        model.write_text(bipyramid(dim=4, head="parameter levine_t = 0.1\n"
                                   "quantity lev info_only method levine_energy global\n"))
        r = evolver(exe, model, 'printf "@@ST end %.17g\\n",lev.value\n')
    yield "survives", r.ended or "ERROR 6117" in r.out, r.why()
    yield "refused", "ERROR 6117" in r.out, "no ERROR 6117"
    return r


def knot_forces_case(exe, method, curve, power=2, args=(), points=KNOT_POINTS):
    """The forces of a knot energy must be the slope of the energy."""
    h = 1e-5
    script = ("set edge tension 0\nrecalc\nm 0\ng\n"
              'foreach vertex vv do printf "@@F %.12g %.12g %.12g\\n",vv.v_force[1],'
              "vv.v_force[2],vv.v_force[3]\n")
    for v in range(1, 7):
        for c in "xyz":
            script += (f"old := vertex[{v}].{c}\nvertex[{v}].{c} := old+{h}\nrecalc\n"
                       f"up := total_energy\nvertex[{v}].{c} := old-{h}\nrecalc\n"
                       f'printf "@@N %.12g\\n",(total_energy-up)/2/{h}\n'
                       f"vertex[{v}].{c} := old\n")
    with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
        model = Path(tmp) / "knot.fe"
        model.write_text(
            f"string\nspace_dimension 3\nparameter knot_power {power}\n"
            f"quantity pr energy method {method} global\nvertices\n"
            + "".join(f"{i} {x} {y} {z}\n" for i, (x, y, z) in enumerate(points, 1)) + "edges\n"
            + "".join(f"{i + 1} {e}\n" for i, e in enumerate(KNOT_CURVES[curve].split(","))))
        r = evolver(exe, model, script, args)
    yield "survives", r.ended, r.why()
    out = r.out.replace("(NaN)", "nan")
    forces = [float(x) for line in re.findall(r"@@F (.*)", out) for x in line.split()]
    slopes = [float(x) for x in re.findall(r"@@N (.*)", out)]
    yield "usable", len(forces) == len(slopes) == 18 and max(map(abs, slopes)) > 0.1, f"{slopes}"
    worst = max((abs(a - b) for a, b in zip(forces, slopes)), default=math.inf)
    yield "forces", worst < 1e-6 and all(map(math.isfinite, slopes)), (
        f"a force differs from the slope of the energy by {worst:.3g}; {slopes}")
    return r


def knot_pairs_value_case(exe, curve):
    """knot_thickness_p2 and knot_thickness2 against their formulas, calculated here. They use
    the circles through a vertex and each pair of neighbors of another vertex, and the second
    also the circles through a vertex and its own neighbors."""
    edges = [[int(v) - 1 for v in e.split()] for e in KNOT_CURVES[curve].split(",")]
    with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
        model = Path(tmp) / "knot.fe"
        model.write_text(
            "string\nspace_dimension 3\nparameter knot_power 3\n"
            "quantity pr info_only method knot_thickness_p2 global\n"
            "quantity least info_only method knot_thickness2 global\nvertices\n"
            + "".join(f"{i} {x} {y} {z}\n" for i, (x, y, z) in enumerate(KNOT_POINTS, 1))
            + "edges\n" + "".join(f"{i} {a + 1} {b + 1}\n" for i, (a, b) in enumerate(edges, 1)))
        r = evolver(exe, model, 'printf "@@ST end %.17g %.17g\\n",pr.value,least.value\n')

    def radius(*corners):
        a, b, c = (math.dist(KNOT_POINTS[i], KNOT_POINTS[j])
                   for i, j in itertools.combinations(corners, 2))
        s = (a + b + c)/2
        return a*b*c/4/math.sqrt(s*(s - a)*(s - b)*(s - c))

    near = [[sum(e) - v for e in edges if v in e] for v in range(6)]
    length = [sum(math.dist(KNOT_POINTS[v], KNOT_POINTS[w]) for w in near[v])/2 for v in range(6)]
    total = least = 0
    for v in range(6):
        radii = [(radius(v, *pair), w) for w in range(6)
                 for pair in itertools.combinations(near[w], 2) if v not in pair]
        total += length[v]*sum(length[w]/q**3 for q, w in radii if w != v)
        least += min((q for q, w in radii), default=-1)
    yield "survives", r.ended, r.why()
    end = r.state("end") or [0, 0]
    yield "p2", *close(end[:1], [total], 1e-9)
    yield "least", *close(end[1:], [least], 1e-9)
    return r


def proj_knot_value_case(exe, points, power):
    """proj_knot_energy against its formula, calculated here. Evolver counts each ordered pair
    of edges twice."""
    edges = [(a, (a + 1) % 6) for a in range(6)]
    with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
        model = Path(tmp) / "knot.fe"
        model.write_text(
            f"string\nspace_dimension 3\nparameter knot_power {power}\n"
            "quantity pr info_only method proj_knot_energy global\nvertices\n"
            + "".join(f"{i} {x} {y} {z}\n" for i, (x, y, z) in enumerate(points, 1)) + "edges\n"
            + "".join(f"{i} {a + 1} {b + 1}\n" for i, (a, b) in enumerate(edges, 1)))
        r = evolver(exe, model, 'printf "@@ST end %.17g\\n",pr.value\n')
    middle = [[(p + q)/2 for p, q in zip(points[a], points[b])] for a, b in edges]
    side = [[q - p for p, q in zip(points[a], points[b])] for a, b in edges]
    length = [math.hypot(*s) for s in side]
    total = 0
    for i in range(6):
        for j in range(6):
            if i != j:
                away = [q - p for p, q in zip(middle[i], middle[j])]
                far = math.hypot(*away)
                sine = sum(p*q for p, q in zip(away, side[i]))/far/length[i]
                total += 2*length[i]*length[j]*max(1 - sine**2, 0)**(power/2)/far**power
    yield "survives", r.ended, r.why()
    yield "value", *close(r.state("end"), [total], 1e-9)
    return r


def knot_circle_case(exe):
    """For a round circle, the energy less the singular part that uniform_knot_normalizer2
    calculates tends to 4, the energy of a circle found by Freedman, He and Wang."""
    off = []
    for n in (40, 160):
        points = [(math.cos(2*math.pi*i/n), math.sin(2*math.pi*i/n)) for i in range(n)]
        with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
            model = Path(tmp) / "circle.fe"
            model.write_text(
                "string\nspace_dimension 3\nquantity pr info_only method uniform_knot_energy "
                "global\nquantity norm info_only method uniform_knot_normalizer2 global\nvertices\n"
                + "".join(f"{i + 1} {x:.15f} {y:.15f} 0\n" for i, (x, y) in enumerate(points))
                + "edges\n" + "".join(f"{i + 1} {i + 1} {(i + 1) % n + 1}\n" for i in range(n)))
            r = evolver(exe, model, 'printf "@@ST end %.17g\\n",pr.value-norm.value\n')
        yield f"survives_{n}", r.ended, r.why()
        off.append(abs((r.state("end") or [math.inf])[0] - 4))
    yield "near", off[1] < 0.12, f"off by {off}"
    yield "converges", off[1] < 0.3*off[0], f"off by {off}"
    return r


SURFACE_POINTS = ((0.1, 0, 0), (1, 0.2, 0.1), (0.3, 1.1, -0.2), (0.4, 0.6, 1.3), (0.9, 1.4, 1.1),
                  (2.5, 0.3, 0.3), (2.9, 1.2, 0.1))
KNOT_SURFACES = {  # facets between these points
    "closed": ((1, 2, 3), (1, 4, 2), (2, 4, 3), (3, 4, 1)),
    "sheet": ((1, 2, 3), (2, 5, 3), (3, 5, 4)),
    "branched": ((1, 2, 3), (1, 2, 4), (1, 2, 5)),
    "apart": ((1, 2, 3), (1, 4, 2), (2, 4, 3), (3, 4, 1), (5, 6, 7)),
    "disk": ((1, 2, 3), (1, 3, 4), (1, 4, 5), (1, 5, 2)),
}


def knot_surface_file(path, surface, head, dimension=3):
    """Write a datafile for one of KNOT_SURFACES and return its number of vertices."""
    edges, faces = {}, []
    for f in KNOT_SURFACES[surface]:
        faces.append([])
        for a, b in zip(f, f[1:] + f[:1]):
            if (b, a) in edges:
                faces[-1].append(-edges[b, a])
            else:
                faces[-1].append(edges.setdefault((a, b), len(edges) + 1))
    count = max(map(max, KNOT_SURFACES[surface]))
    points = [p + (0.1*i*i % 0.7,)*(dimension - 3) for i, p in enumerate(SURFACE_POINTS, 1)]
    path.write_text(
        f"space_dimension {dimension}\n{head}vertices\n"
        + "".join(f"{i} {' '.join(map(str, p))}\n" for i, p in enumerate(points[:count], 1))
        + "edges\n" + "".join(f"{i} {a} {b}\n" for (a, b), i in edges.items())
        + "faces\n" + "".join(f"{i} {' '.join(map(str, f))}\n" for i, f in enumerate(faces, 1)))
    return count


def surface_forces_case(exe, method, surface, dimension=3, args=()):
    """The forces of an energy between pairs of vertices of a surface must be the slope of
    the energy, also at borders and branches."""
    h = 1e-5
    names = [f"x{i + 1}" for i in range(dimension)]
    head = f"quantity pr energy method {method} global\n"
    if method == "bi_surface":
        head += "scalar_integrand: exp(-(" + "+".join(
            f"{i + 1}*{c}^2" for i, c in enumerate(names)) + "))\n"
    with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
        model = Path(tmp) / "knot_surface.fe"
        count = knot_surface_file(model, surface, head, dimension)
        script = ("set facet tension 0\nrecalc\nm 0\ng\nforeach vertex vv do "
                  f'printf "@@F{" %.12g"*dimension}\\n",'
                  + ",".join(f"vv.v_force[{i + 1}]" for i in range(dimension)) + "\n")
        for v in range(1, count + 1):
            for c in names:
                script += (f"old := vertex[{v}].{c}\nvertex[{v}].{c} := old+{h}\nrecalc\n"
                           f"up := total_energy\nvertex[{v}].{c} := old-{h}\nrecalc\n"
                           f'printf "@@N %.12g\\n",(total_energy-up)/2/{h}\n'
                           f"vertex[{v}].{c} := old\n")
        r = evolver(exe, model, script, args)
    yield "survives", r.ended, r.why()
    forces = [float(x) for line in re.findall(r"@@F (.*)", r.out) for x in line.split()]
    slopes = [float(x) for x in re.findall(r"@@N (.*)", r.out)]
    yield ("usable", len(forces) == len(slopes) == count*dimension
           and max(map(abs, slopes)) > 0.05, f"{slopes}")
    worst = max((abs(a - b) for a, b in zip(forces, slopes)), default=math.inf)
    yield "forces", worst < 1e-6, f"a force differs from the slope of the energy by {worst:.3g}"
    return r


# Periods of a torus, not at right angles.
TORUS_PERIODS = ((1.9, 0.1, 0), (0, 1.4, 0.2), (0.1, 0, 1.4))


def torus_cells(points, edges):
    """Cell of the torus that each point lies in. The lowest point of every connected part
    stays in cell 0, which is how methods that compare pairs of elements lay out the parts."""
    m = [list(row) for row in zip(*TORUS_PERIODS)]
    def det(a):
        return sum(a[0][i]*(a[1][(i + 1) % 3]*a[2][(i + 2) % 3] - a[1][(i + 2) % 3]*a[2][(i + 1) % 3])
                   for i in range(3))
    cells = [[math.floor(det([[p[r] if c == k else m[r][c] for c in range(3)] for r in range(3)])
                         / det(m) + 0.3) for k in range(3)] for p in points]
    part = list(range(len(points)))
    for _ in points:
        for a, b in edges:
            part[a] = part[b] = min(part[a], part[b])
    return [[c - d for c, d in zip(cells[i], cells[part[i]])] for i in range(len(points))]


def torus_file(path, head, points, edges, faces=(), around=()):
    """Write a datafile with the points moved to one cell of a torus and the edges wrapped.
    Edges with numbers in around go once more around the torus."""
    cells = torus_cells(points, edges)
    with open(path, "w") as f:
        f.write(head + "torus\nperiods\n" + "".join(f"{a} {b} {c}\n" for a, b, c in TORUS_PERIODS)
                + "vertices\n")
        for i, (p, cell) in enumerate(zip(points, cells), 1):
            x = [p[k] - sum(n*q[k] for n, q in zip(cell, TORUS_PERIODS)) for k in range(3)]
            f.write(f"{i} {' '.join(f'{c:.17g}' for c in x)}\n")
        f.write("edges\n")
        for i, (a, b) in enumerate(edges, 1):
            wrap = [d - c for c, d in zip(cells[a], cells[b])]
            wrap[0] += i in around
            f.write(f"{i} {a + 1} {b + 1} {' '.join({0: '*', 1: '+', -1: '-'}[w] for w in wrap)}\n")
        if faces:
            f.write("faces\n" + "".join(f"{i} {' '.join(map(str, e))}\n" for i, e in enumerate(faces, 1)))
    return cells


def space_file(path, head, points, edges, faces=()):
    path.write_text(
        head + "vertices\n" + "".join(f"{i} {x} {y} {z}\n" for i, (x, y, z) in enumerate(points, 1))
        + "edges\n" + "".join(f"{i} {a + 1} {b + 1}\n" for i, (a, b) in enumerate(edges, 1))
        + ("faces\n" + "".join(f"{i} {' '.join(map(str, e))}\n" for i, e in enumerate(faces, 1))
           if faces else ""))


def torus_shape(shape):
    """Points, edges and faces of one of KNOT_CURVES or KNOT_SURFACES, and its model."""
    if shape in KNOT_CURVES:
        edges = [tuple(int(v) - 1 for v in e.split()) for e in KNOT_CURVES[shape].split(",")]
        return KNOT_POINTS, edges, (), "string\n"
    name = shape.removesuffix("_surface")
    edges, faces = [], []
    for f in KNOT_SURFACES[name]:
        faces.append([])
        for a, b in zip(f, f[1:] + f[:1]):
            if (b - 1, a - 1) in edges:
                faces[-1].append(-edges.index((b - 1, a - 1)) - 1)
            else:
                if (a - 1, b - 1) not in edges:
                    edges.append((a - 1, b - 1))
                faces[-1].append(edges.index((a - 1, b - 1)) + 1)
    return SURFACE_POINTS[:max(map(max, KNOT_SURFACES[name]))], edges, faces, ""


def torus_pairs_case(exe, method, kind, shape, setup="", args=()):
    """A curve or surface must have the same energy, forces and values of single elements on a
    torus, where it crosses the edges of the cell, as in space."""
    points, edges, faces, model = torus_shape(shape)
    forces = method not in NO_FORCES
    head = (f"{model}space_dimension 3\nparameter knot_power 2\nparameter surface_knot_power 4\n"
            f"quantity pr {'energy' if forces else 'info_only'} method {method} global\n")
    if method == "bi_surface":
        head += "scalar_integrand: exp(-(x^2+2*y^2+3*z^2))\n"
    script = ("set edge tension 0\n" + ("set facet tension 0\n" if faces else "") + setup
              + 'recalc\nprintf "@@V %.15g\\n",pr.value\n')
    if forces:
        script += 'm 0\ng\nforeach vertex vv do printf "@@V %.15g %.15g %.15g\\n",' \
                  "vv.v_force[1],vv.v_force[2],vv.v_force[3]\n"
    # Values of single elements right after vertices moved.
    script += ("foreach vertex vv do { vv.x += 0.01*sin(vv.id); vv.z += 0.02*cos(vv.id) }\n"
               f'foreach {kind} ee do printf "@@V %.15g\\n",ee.pr\n')
    runs = []
    with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
        path = Path(tmp) / "pairs.fe"
        space_file(path, head, points, edges, faces)
        runs.append(evolver(exe, path, script))
        cells = torus_file(path, head, points, edges, faces)
        runs.append(evolver(exe, path, script, args))
    space, torus = ([float(x) for line in re.findall(r"@@V ([-\d].*)", r.out.replace("(NaN)", "0"))
                     for x in line.split()] for r in runs)
    yield "survives", all(r.ended for r in runs), runs[0].why() + runs[1].why()
    yield "crosses", sum(any(c) for c in cells) > 1, f"cells {cells}"
    yield "usable", len(space) > 2 and any(space) and all(map(math.isfinite, space)), f"{space}"
    worst = max((abs(a - b) for a, b in zip(space, torus)), default=math.inf)
    # average_crossings has arc cosines near 1, which magnify rounding.
    yield "same", (len(space) == len(torus) and worst <= 1e-7*max(map(abs, space), default=0)), (
        f"differs by {worst:.3g}: {space[:4]} in space, {torus[:4]} on the torus")
    return runs[1]


def torus_around_case(exe):
    """A curve that goes around a torus has no shape in space, so methods that compare pairs of
    elements must refuse it."""
    points, edges, _, model = torus_shape("closed")
    runs = []
    with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
        path = Path(tmp) / "around.fe"
        for method in ("edge_length", "knot_energy"):
            torus_file(path, f"{model}space_dimension 3\nquantity pr info_only method {method} global\n",
                       points, edges, around=(1,))
            runs.append(evolver(exe, path, 'printf "@@ST end %g\\n",pr.value\n'))
    yield "survives", all(r.ended or "ERROR 6115" in r.out for r in runs), runs[1].why()
    yield "other_methods", runs[0].state("end") is not None and "ERROR" not in runs[0].out, runs[0].why()
    yield "refused", "ERROR 6115" in runs[1].out, "no ERROR 6115"
    return runs[1]


NO_FORCES = {"edge_min_knot_energy", "average_crossings", "knot_thickness", "knot_thickness2",
             "knot_local_thickness", "true_writhe", "true_average_crossings"}
TORUS_PAIRS = {  # methods that compare pairs of elements
    "closed": {"vertex": """knot_energy uniform_knot_energy knot_thickness_0 knot_thickness
                   knot_thickness_p knot_thickness_p2 knot_thickness2 knot_local_thickness""",
               "edge": """edge_min_knot_energy edge_knot_energy buck_knot_energy proj_knot_energy
                   sin_knot_energy circle_knot_energy writhe average_crossings true_writhe
                   true_average_crossings"""},
    "link": {"vertex": "knot_energy knot_thickness_0", "edge": "edge_knot_energy writhe"},
    "closed_surface": {"vertex": "knot_energy facet_knot_energy facet_knot_energy_fix bi_surface"},
    "apart_surface": {"vertex": "facet_knot_energy", "facet": "sphere_knot_energy"},
}


def facet_knot_value_case(exe):
    """facet_knot_energy must be the sum over pairs of a third of the areas around each
    vertex, over the distance to the power surface_knot_power."""
    with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
        model = Path(tmp) / "knot_surface.fe"
        knot_surface_file(model, "sheet", "parameter surface_knot_power 3\n"
                          "quantity pr info_only method facet_knot_energy global\n")
        r = evolver(exe, model, 'printf "@@ST end %.17g\\n",pr.value\n')

    def minus(a, b):
        return [x - y for x, y in zip(a, b)]

    share = [0.0]*5
    for f in KNOT_SURFACES["sheet"]:
        a, b, c = (SURFACE_POINTS[v - 1] for v in f)
        u, w = minus(b, a), minus(c, a)
        uu, uw, ww = (sum(x*y for x, y in zip(p, q)) for p, q in ((u, u), (u, w), (w, w)))
        for v in f:
            share[v - 1] += math.sqrt(uu*ww - uw*uw)/6
    expected = sum(share[i]*share[j]/math.dist(SURFACE_POINTS[i], SURFACE_POINTS[j])**3
                   for i in range(5) for j in range(5) if i != j)
    yield "survives", r.ended, r.why()
    yield "value", *close(r.state("end"), [expected], 1e-9)
    return r


def facet_knot_fix_case(exe):
    """The correction for adjacent vertices must be the whole facet_knot_energy of a
    tetrahedron, where all vertices are adjacent."""
    with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
        model = Path(tmp) / "knot_surface.fe"
        knot_surface_file(model, "closed", "quantity pr info_only method facet_knot_energy global\n"
                          "quantity adjacent info_only method facet_knot_energy_fix global\n")
        r = evolver(exe, model, 'printf "@@ST end %.17g %.17g\\n",pr.value,adjacent.value\n')
    yield "survives", r.ended, r.why()
    end = r.state("end") or [0, 1]
    yield "same", *close(end[:1], end[1:], 1e-9)
    return r


def bi_surface_area_case(exe):
    """With an integrand of 1 between two surfaces, bi_surface is twice the product of their
    areas, since it has each pair in both orders."""
    with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
        model = Path(tmp) / "knot_surface.fe"
        knot_surface_file(model, "apart", "define vertex attribute bi_surface_attr integer\n"
                          "quantity pr info_only method bi_surface global\nscalar_integrand: 1\n")
        r = evolver(exe, model, "set vertex bi_surface_attr 1 where id > 4\nrecalc\n"
                    'printf "@@ST end %.17g %.17g\\n",pr.value,'
                    "2*sum(facet where id < 5,area)*sum(facet where id == 5,area)\n")
    yield "survives", r.ended, r.why()
    end = r.state("end") or [0, 1]
    yield "areas", *close(end[:1], end[1:], 1e-9)
    return r


NAMED = "quantity pr energy method {} global\n"
BUILT_IN = {  # the energies of the first lines of a datafile
    "plain": "SQUARE_CURVATURE: 1\n",
    "eff_area": "effective_area\nSQUARE_CURVATURE: 1\n",
    "normal": "normal_curvature\nSQUARE_CURVATURE: 1\n",
    "integral": "mean_curvature_integral: 1\n",
}
H_ZERO = "parameter h_zero = 0.3\n"
PLANE = "constraint 1\nformula: 0.3*x + 0.2*y + z = 0.1\n"
ELLIPSOID = "constraint 1\nformula: x^2 + y^2 + 2*z^2 = 1\n"
HELIX = "boundary 1 parameters 1\nx1: 1.1*cos(p1)\nx2: sin(p1)\nx3: 0.2*p1\n"


def curvature_file(path, surface, head, places=None, flat=False, loose=False):
    """Write a datafile for a curvature energy and return its number of vertices. places has
    a line for some of the vertices; one that starts with a space goes after coordinates."""
    count = knot_surface_file(path, surface, head)
    before, vertices, edges = re.match(r"(.*\nvertices\n)(.*)(edges\n.*)", path.read_text(),
                                       re.S).groups()
    lines = vertices.splitlines()
    if flat:
        lines = ["1 0 0 0", "2 1 0 0", "3 0 1 0", "4 -1 0 0", "5 0 -1 0"]
    for v, text in (places or {}).items():
        lines[v - 1] = lines[v - 1] + text if text[0] == " " else f"{v} {text}"
    if loose:
        lines.append("6 2 2 2")
        edges = edges.replace("faces\n", "98 1 6\nfaces\n")
    path.write_text(before + "\n".join(lines) + "\n" + edges)
    return count


def curvature_forces_case(exe, head, surface="disk", places=None, start="", args=(), **options):
    """The forces of a curvature energy must be the slope of the energy for the way a vertex
    really moves, for it can be on a constraint or a boundary."""
    h = 1e-5
    with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
        model = Path(tmp) / "curvature.fe"
        count = curvature_file(model, surface, head, places, **options)
        script = ("set facet tension 0\n" + start + "recalc\nm 0\ng\nforeach vertex vv do "
                  'printf "@@F %.12g %.12g %.12g\\n",vv.v_force[1],vv.v_force[2],vv.v_force[3]\n')
        moves = []
        for v in range(1, count + 1):
            place = (places or {}).get(v, "")
            if "fixed" in place:
                continue
            script += "".join(f"old{c} := vertex[{v}].{c}\n" for c in "xyz")
            for c in ("p1",) if "boundary" in place else "xyz":
                back = f"vertex[{v}].{c} := old\n"
                if "constraint" in place:  # every change projects to the constraint
                    back = ("for ( n := 0 ; n < 60 ; n += 1 ) { "
                            + " ".join(f"vertex[{v}].{d} := old{d};" for d in "xyz") + " }\n")
                at = (f'printf "@@P %.15g %.15g %.15g %.15g\\n",vertex[{v}].x,vertex[{v}].y,'
                      f"vertex[{v}].z,total_energy\n")
                script += (f"old := vertex[{v}].{c}\nvertex[{v}].{c} := old+{h}\nrecalc\n{at}"
                           f"{back}vertex[{v}].{c} := old-{h}\nrecalc\n{at}{back}")
                moves.append(v - 1)
        r = evolver(exe, model, script, args, timeout=20)
    yield "survives", r.ended, r.why()
    out = re.sub(r"(?i)\(?-?nan\)?", "nan", r.out)
    forces, places = ([[float(x) for x in line.split()] for line in re.findall(f"@@{k} (.*)", out)]
                      for k in "FP")
    ok = len(forces) == count + ("loose" in options) and len(places) == 2*len(moves)
    slopes = [(b[3] - a[3])/2/h for a, b in zip(places[::2], places[1::2])]
    yield "usable", ok and max(map(abs, slopes)) > 0.05, f"{slopes}"
    if not ok:
        return r
    worst = max(abs(sum(f*(p - q) for f, p, q in zip(forces[v], a, b))/2/h - s)
                for v, a, b, s in zip(moves, places[::2], places[1::2], slopes))
    # Vertices do not come back to the same place of a constraint.
    limit = 5e-4 if "constraint" in head else 1e-7
    yield "forces", worst < limit*max(map(abs, slopes)), (
        f"a force differs from the slope of the energy by {worst:.3g}; {slopes}")
    return r


def curvature_h_zero_value_case(exe):
    """The built-in energy with h_zero must be the same as the named method at constraints."""
    r = []
    for head in (BUILT_IN["plain"], NAMED.format("sq_mean_curvature")):
        with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
            model = Path(tmp) / "curvature.fe"
            curvature_file(model, "disk", H_ZERO + PLANE + head,
                           {2: " constraint 1", 3: " constraint 1"})
            r.append(evolver(exe, model, 'set facet tension 0\nrecalc\n'
                             'printf "@@ST end %.17g\\n",total_energy\n'))
        yield f"survives {len(r)}", r[-1].ended, r[-1].why()
    yield "same", *close(r[0].state("end"), r[1].state("end"), 1e-9)
    return r[0]


TENSION_HESSIANS = {  # films without bodies, so that hessian does not convert them
    "free": """vertices
1 0.1 0.2 0 fixed
2 -0.3 0.4 0.1 fixed
3 -0.2 -0.3 0
4 0.4 -0.1 0.2 fixed
edges
1 1 2
2 2 3
3 3 4
4 4 1
5 1 3
faces
1 1 2 -5
2 5 3 4
""",
    "constraint": """constraint 1
formula: x^2 + y^2 = 1
vertices
1 1 0 0 constraint 1
2 0 1 0.2 constraint 1
3 0 0.8 1 fixed
4 0.9 0 1.3 fixed
edges
1 1 2 constraint 1
2 2 3
3 3 4
4 4 1
faces
1 1 2 3 4
""",
    "boundary": """boundary 1 parameters 1
x1: cos(p1)
x2: sin(p1)
x3: 0.1*p1
vertices
1 0.1 boundary 1
2 1.5 boundary 1
3 0 0.8 1 fixed
4 0.9 0 1.3 fixed
edges
1 1 2 boundary 1
2 2 3
3 3 4
4 4 1
faces
1 1 2 3 4
""",
    "torus": """torus
periods
1 0 0
0 1 0
0 0 1
vertices
1 0.9 0.1 0.2 fixed
2 0.4 0.3 0.1 fixed
3 0.5 0.8 0.4 fixed
4 0.1 0.7 0.9 fixed
edges
1 1 2 + * *
2 2 3 * * *
3 3 1 - * *
4 3 4 * * *
5 4 1 - * *
faces
1 1 2 3
2 -3 4 5
""",
}


def tension_hessian_case(exe, text):
    """hessian must move a film whose edges have tension the same before and after
    converting to named quantities."""
    show = ('recalc\nprintf "@@ST {} %.17g %.17g\\n",total_energy,'
            "sum(vertex,x+2*y+3*z)\n").format
    runs = []
    for convert in ("", "convert_to_quantities\n"):
        with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
            model = Path(tmp) / "tension.fe"
            model.write_text(text)
            r = evolver(exe, model, "r\nset edge tension 0.3 where id % 3 == 0\ng 5\n" + convert
                        + show("start") + "hessian\n" + show("one") + "hessian\n" + show("two"))
        yield ("converted" if convert else "plain") + "_survives", r.ended, r.why()
        runs.append(r)
    start, one = (runs[1].state(k) or [0, 0] for k in ("start", "one"))
    yield "moved", abs(start[1] - one[1]) > 1e-5, f"{start}, {one}"
    for step in ("start", "one", "two"):
        yield step, *close(runs[0].state(step), runs[1].state(step), 1e-8)
    return runs[0]


# Commands that change a tension or density, with the energy that they should lead to.
FILM = "sum(facet,area*{})".format
DENSITY_CHANGES = {
    "edge_one": ("quantity_cube.fe", "set edge tension 1 where id < 4",
                 FILM(1) + "+sum(edge where id<4,length)"),
    "edge_assign_one": ("quantity_cube.fe", "edge[1].tension := 1", FILM(1) + "+edge[1].length"),
    "edge_add_one": ("quantity_cube.fe", "edge[1].tension += 1", FILM(1) + "+edge[1].length"),
    "facet_add_one": ("quantity_cube.fe", "facet[1].tension += 1", FILM(1) + "+facet[1].area"),
    "facet_unset": ("quantity_cube.fe", "set facet tension 2\nunset facet tension", FILM(1)),
    "edge_unset": ("quantity_cube.fe", "set edge tension 2\nunset edge tension", FILM(1)),
    "string_unset": ("quantity_string.fe", "set edge tension 2\nunset edge tension",
                     "sum(edge,length)"),
}


def density_change_case(exe, model, command, energy):
    for convert in ("", "convert_to_quantities\n"):
        r = evolver(exe, FIXTURES / model, "set body density 0\n" + convert + command
                    + '\nrecalc\nprintf "@@ST end %.17g %.17g\\n",total_energy,' + energy + "\n")
        name = "converted" if convert else "plain"
        got = r.state("end") or [0, 1]
        yield f"{name}_survives", r.ended, r.why()
        yield name, *close(got[:1], got[1:], 1e-9)
    return r


def film_gravity_case(exe, setup):
    """A tension on the edges around an open film must not change its gravity. The weight of
    a unit cube standing on z = 0 is 1/2 in energy."""
    r = evolver(exe, FIXTURES / "content_box.fe",
                setup + "set body density 1\nG 1\nset facet tension 0\n"
                "set edge tension 2 where id <= 4\nm 0\ng\nrecalc\n"
                'printf "@@ST end %.17g\\n",total_energy\n',
                prepend="#define LIMIT\n#define RIM 0\n#define ONRIM\n")
    yield "survives", r.ended, r.why()
    yield "energy", *close(r.state("end"), [8.5], 1e-9)
    return r


STABILITY = {  # name: (model, commands that leave one vertex free to move)
    "fixed": (SAMPLES / "cube.fe", "r\nset vertex fixed where id != 5\n"),
    "constraint": (FIXTURES / "drop_constraint.fe", "r\nset vertex fixed where id != 1\n"),
    "boundary": (FIXTURES / "drop_boundary.fe", "r\nset vertex fixed where id != 1\n"),
}


def stability_single_case(exe, model, setup):
    """With one free vertex, the eigenvalue is 6/(area of the facets around it)."""
    area = ('printf "@@ST area %.17g\\n",'
            "sum(vertex vv where not vv.fixed,sum(vv.facet,area))\n")
    r, ratios = stability_ratios(exe, model, setup + area)
    yield "survives", r.ended, r.why()
    expected = 6 / r.state("area")[0] if r.state("area") else float("nan")
    yield "value", len(ratios) == 20 and abs(ratios[-1] - expected) < 2e-6, \
        f"last ratio {ratios[-1] if ratios else None}, expected {expected:.6f}"
    return r


def stability_same_surface_case(exe):
    """A contact line held by a constraint or by a boundary must give the same ratios."""
    a, ra = stability_ratios(exe, FIXTURES / "drop_constraint.fe", "r\nr\n")
    b, rb = stability_ratios(exe, FIXTURES / "drop_boundary.fe", "r\nr\n")
    yield "survives", a.ended and b.ended, f"{a.why()}; {b.why()}"
    yield "same_ratios", len(ra) == 20 and diff(ra, rb) < 1e-6, f"{ra[-1:]} and {rb[-1:]}"
    yield "ratios_increase", ra == sorted(ra), str(ra)
    return b


def stability_none_free_case(exe):
    r, ratios = stability_ratios(exe, SAMPLES / "cube.fe", "set vertex fixed\n")
    yield "survives", r.ended, r.why()
    yield "says_so", not ratios and "No vertices are free" in r.out, f"ratios: {ratios}"
    return r


def delete_facet_case(exe):
    """Deleting a facet wrote past an array on the stack; the asan suite sees that."""
    r = evolver(exe, SAMPLES / "cube.fe", "r\nr\ndelete facet where id < 20\n"
                + mark("CHECK") + "C\n" + mark("CHECKEND") + "g 5\n")
    yield "survives", r.ended, r.why()
    yield "deletes", "Facets deleted: 19" in r.out, r.out[-300:]
    yield "consistent", "Checks completed" in r.between("CHECK", "CHECKEND"), r.out[-300:]
    return r


SQUARE_LOOP = """string
space_dimension 2
vertices
1 0 0
2 1 0
3 1 1
4 0 1
edges
1 1 2
2 2 3
3 3 4
4 4 1
faces
1 1 2 3 4
bodies
1 1 volume 1
"""


def facet_crosscut_case(exe, setup):
    """Without a torus or symmetry group, the wrap of the new edge came from unset memory."""
    with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
        model = Path(tmp) / "loop.fe"
        model.write_text(SQUARE_LOOP)
        r = evolver(exe, model, setup + "ne := facet_crosscut(1,1,3)\n"
                    + 'printf "@@ST cut %g %g %.17g\\n",edge_count,facet_count,edge[ne].length\n'
                    + mark("CHECK") + "C\n" + mark("CHECKEND"))
    yield "survives", r.ended, r.why()
    yield "cut", *close(r.state("cut"), [5, 2, math.sqrt(2)], 1e-12)
    check = r.between("CHECK", "CHECKEND")  # a stray wrap damages the list of free edges
    yield "consistent", "Checks completed" in check and "freelist" not in check, check
    return r


def binary_printf_case(exe, order):
    """The four byte floats were shifted by one byte in the order the machine does not use."""
    with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
        out = Path(tmp) / "out.bin"
        r = evolver(exe, SAMPLES / "cube.fe",
                    f'{order}_endian on\nbinary_printf "%d%ld%f%lf",258,16909060,1.1,1.1 >> "{out}"\n')
        got = out.read_bytes() if out.exists() else b""
    want = struct.pack({"big": ">", "little": "<"}[order] + "hifd", 258, 16909060, 1.1, 1.1)
    yield "survives", r.ended, r.why()
    yield "bytes", got == want, f"{got.hex()} instead of {want.hex()}"
    return r


LONG_ATTRIBUTE = "a" * 63  # the greatest length that is kept
ATTRIBUTE_FORMULAS = f"""define vertex attribute vv2 real function {{ self.vv2 := self.x+2*self.y }}
define facet attribute minz real function
    {{self.minz := min(self.vertex,z);}}
define edge attribute idsum integer function {{
  local ids;
  ids := 0;
  foreach self.vertex vv do ids += vv.id;
  self.idsum := ids
}}
define vertex attribute {LONG_ATTRIBUTE} real function {{ self.{LONG_ATTRIBUTE} := self.z }}
parameter after = 3
"""


def attribute_formula_case(exe, where):
    """Attributes with a formula were refused in datafiles, and "print" of one attribute gave
    the stored value without using the formula."""
    text = (SAMPLES / "cube.fe").read_text()
    sums = [3, 1, 7, 21, 7]  # over 14 vertices, since the faces get one in the middle
    show = ('printf "@@ST {} %g %g %g %g %g\\n",vertex[3].vv2,facet[5].minz,edge[3].idsum,'
            f"sum(vertex,vv2),sum(vertex,{LONG_ATTRIBUTE})\n").format
    with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
        model, dumped = Path(tmp) / "formula.fe", Path(tmp) / "dumped.fe"
        model.write_text(ATTRIBUTE_FORMULAS + text if where == "datafile" else
                         "parameter after = 3\n" + text)
        script = "" if where == "datafile" else ATTRIBUTE_FORMULAS.rpartition("parameter")[0]
        r = evolver(exe, model, script + mark("PRINT") + "print vertex[3].vv2\n" + mark("PRINTED")
                    + 'printf "@@ST after %g\\n",after\n' + show("first")
                    + f'dump "{dumped}"\n')
        yield "survives", r.ended, r.why()
        yield "accepted", "ERROR" not in r.out, r.out[-300:]
        shown = re.findall(r"[-\d.]+", r.between("PRINT", "PRINTED"))
        yield "print", shown[:1] == ["3"], f"{shown}"
        yield "rest_read", *close(r.state("after"), [3], 0)
        yield "values", *close(r.state("first"), sums, 1e-12)
        if dumped.exists():
            again = evolver(exe, dumped, show("again"))
            yield "reloaded", *close(again.state("again"), sums, 1e-12)
        else:
            yield "reloaded", False, "no dump"
    return r


def attribute_bad_formula_case(exe):
    """A formula with an error must be refused, not crash or be ignored."""
    with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
        model = Path(tmp) / "bad.fe"
        model.write_text("define vertex attribute vv2 real function { self.vv2 := := }\n"
                         + (SAMPLES / "cube.fe").read_text())
        r = evolver(exe, model, "")
    yield "survives", r.rc is not None and r.rc >= 0, r.why()
    yield "refused", "ERROR 3988" in r.out or "ERROR 2099" in r.out, r.out[-300:]
    return r


def command_text_case(exe):
    """Formats without arguments lost "%" or read arguments that were not there, and
    "set name := value" defined a variable called "set"."""
    long_a, long_b = "v" * 40 + "a", "v" * 40 + "b"
    # In a literal format, the parser refuses conversions without arguments.
    script = ('fmt := "@@PC 100%% %d %s\\n"\nprintf fmt\nprintf "@@LC 7%%\\n"\nerrprintf "@@EC 5%%\\n"\n'
              f"set foo := 3\nset {long_a} := 4\nset {long_b} := 5\n{long_a}c := 6\n{long_b}c ::= 7\n"
              + "".join(f'printf "@@ST v{k} %g\\n",{v}\n' for k, v in enumerate(
                  ("foo", long_a, long_b, long_a + "c", long_b + "c"))))
    r = evolver(exe, SAMPLES / "cube.fe", script)
    yield "survives", r.ended, r.why()
    yield "printf", "@@PC 100% %d %s\n" in r.out, r.out[-300:]
    yield "literal", "@@LC 7%\n" in r.out, r.out[-300:]
    yield "errprintf", "@@EC 5%\n" in r.out, r.out[-300:]
    yield "set", *close([v for k in range(5) for v in r.state(f"v{k}") or [None]], [3, 4, 5, 6, 7], 0)
    return r


def long_macro_case(exe):
    """Macros with names of 30 characters or more were never recognised."""
    names = ["M" * 29 + "x", "M" * 45 + "y", "M" * 45 + "z"]
    text = "".join(f"#define {n} {k}\n" for k, n in enumerate(names, 3))
    text += "".join(f"parameter par{k} = {n}\n" for k, n in enumerate(names))
    r = evolver(exe, SAMPLES / "cube.fe", 'printf "@@ST pars %g %g %g\\n",par0,par1,par2\n',
                prepend=text)
    yield "survives", r.ended, r.why()
    yield "values", *close(r.state("pars"), [3, 4, 5], 0)
    return r


def long_transform_expr_case(exe):
    """Only the first 100 characters of transform_expr were kept, without an end."""
    text = "|".join("a" * 100)  # 199 characters
    head = "view_transform_generators 1\n-1 0 0 0\n0 1 0 0\n0 0 1 0\n0 0 0 1\n"
    r = evolver(exe, SAMPLES / "cube.fe", f'transform_expr "{text}"\n' + mark("EXPR")
                + "print transform_expr\n" + mark("SHOWN"), prepend=head)
    yield "survives", r.ended, r.why()
    yield "kept", text in r.between("EXPR", "SHOWN"), r.out[-300:]
    return r


def nested_file_error_case(exe):
    """The message for an error in nested command files overflowed when a name was long."""
    with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
        inner, outer = Path(tmp) / "inner.cmd", Path(tmp) / ("o" * 150 + ".cmd")
        inner.write_text("foo := := 3\n")
        outer.write_text(f'read "{inner}"\n')
        r = evolver(exe, SAMPLES / "cube.fe", f'read "{outer}"\n' + state("end"))
    yield "survives", r.ended, r.why()
    yield "message", f"called from file {outer} at line" in r.out, r.out[-300:]
    return r


def bad_phase_file_case(exe):
    """A phase file without the number of phases made the size of the table arbitrary."""
    with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
        phases = Path(tmp) / "phases.dat"
        phases.write_text("no number here\n")
        r = evolver(exe, SAMPLES / "cube.fe", "", prepend=f'PHASEFILE "{phases}"\n')
    yield "survives", r.rc is not None and r.rc >= 0, r.why()
    yield "refused", "ERROR 7765" in r.out, r.out[-300:]
    return r


def long_line_case(exe, length, how):
    """Lines were read in pieces of 200 characters, at the prompt and in command files."""
    terms = length // 5
    name = "v" * 40
    # Continued lines and strings, which are read by the lexer, were cut as well.
    lines = ("plain := 1" + "+1111" * terms + "\n"
             + "cont := 1 + \\\n0" + "+1111" * terms + "\n"
             + f'text := "{"ab" * (length // 2)}"\n'
             + "{ if 1 then\n{ inner := 1" + "+1111" * terms + " }\n}\n"
             + f"{name} := 7; " + f"{name} += 1; " * (length // 50) + "\n")
    show = (f'printf "@@ST sums %d %d %d %d\\n",plain,cont,inner,{name}\n'
            'printf "@@TEXT %s\\n",text\n')
    with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
        if how == "file":
            (Path(tmp) / "long.cmd").write_text(lines)
            lines = f'read "{tmp}/long.cmd"\n'
        r = evolver(exe, SAMPLES / "cube.fe", lines + show)
    total = 1 + 1111 * terms
    yield "survives", r.ended, r.why()
    yield "sums", *close(r.state("sums"), [total] * 3 + [7 + length // 50], 0)
    yield "text", f"@@TEXT {'ab' * (length // 2)}\n" in r.out, r.out[-300:]
    return r


def long_history_case(exe):
    """The oldest command could lose its end, and "history" then read past the buffer."""
    script = "".join(f'text{k} := "{str(k) * 3000}"\n' for k in range(1, 6))
    r = evolver(exe, SAMPLES / "cube.fe", script + mark("LIST") + "history\n" + mark("DONE")
                + f'text6 := "{"6" * 9000}"\n' + mark("AFTER") + "history\n")
    listed = r.between("LIST", "DONE")
    yield "survives", r.ended, r.why()
    yield "newest", "5" * 3000 in listed, listed[-300:]
    # Commands that no longer fit are dropped, not cut.
    pieces = [m for m in re.findall(r'text\d := "(\d+)"?', listed) if len(m) != 3000]
    yield "whole", not pieces, f"{len(pieces)} commands were cut"
    yield "too_long", "WARNING 1585" in r.out and "6" * 100 not in r.between("AFTER"), r.out[-300:]
    return r


def simplex_delete_case(exe):
    """Deleting several simplices used outdated lists of the facets at a vertex."""
    script = "r\nr\ndelete facet where id < 60\n" \
             'printf "@@ST after %g %g\\n",sum(vertex,valence)-4*facet_count,facet_count\nC\n'
    r = evolver(exe, SAMPLES / "simplex3.fe", script)
    after = r.state("after")
    yield "survives", r.ended, r.why()
    yield "lists", bool(after) and after[0] == 0, f"{after}"
    yield "deleted", bool(after) and 0 < after[1] < 320, f"{after}"
    return r


def simplex_delete_shortest_case(exe):
    """Only some edges were compared to find the shortest, and only in some coordinates."""
    r = None
    for facet in (1, 2, 5, 9, 14, 20):
        shape = ("r\nset vertex x x+.02*sin(7*id)\nset vertex y y+.02*sin(11*id)\n"
                 "set vertex z z+.02*sin(13*id)\nset vertex x[4] x[4]+.02*sin(17*id)\n")
        places = 'foreach facet[%d].vertex vv do printf "@@AT %%d %%.12g %%.12g %%.12g %%.12g\\n",' \
                 "vv.id,vv.x,vv.y,vv.z,vv.x[4]\n" % facet
        r = evolver(exe, SAMPLES / "simplex3.fe", shape + places + mark("GO")
                    + f"delete facet[{facet}]\n" + mark("LEFT")
                    + 'foreach vertex vv do printf "@@ID %d\\n",vv.id\n')
        yield f"survives_{facet}", r.ended, r.why()
        points = {int(v[0]): [float(c) for c in v[1:]]
                  for v in re.findall(r"@@AT (\S+) (\S+) (\S+) (\S+) (\S+)", r.out)}
        left = {int(v) for v in re.findall(r"@@ID (\d+)", r.between("LEFT"))}
        gone = set(points) - left
        near = min(itertools.combinations(points, 2),
                   key=lambda p: math.dist(points[p[0]], points[p[1]]), default=())
        yield f"shortest_{facet}", len(gone) == 1 and gone <= set(near), f"{gone} gone, nearest {near}"
    return r


def painter_sweeps_case(exe, setup, sweeps):
    """With little memory free, the painter algorithm draws a surface in several sweeps.
    The limit was much too large; with a right one, the sweeps crashed or lost facets."""
    drawn = []
    with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
        for name, env in (("whole", {}), ("swept", {"EVTEST_FREERAM": "100000"})):
            r = evolver(exe, SAMPLES / "cube.fe", setup + f'postscript "{tmp}/{name}"\n', env=env)
            yield f"survives_{name}", r.ended, r.why()
            path = Path(tmp) / f"{name}.ps"
            text = path.read_text() if path.exists() else ""
            drawn.append([l for l in text.splitlines() if not l.startswith("%")])
    count = r.out.count("Sweep completed")
    yield "sweeps", count >= sweeps, f"{count} sweeps"
    yield "same", len(drawn[0]) > 100 and drawn[0] == drawn[1], \
        f"{len(drawn[0])} lines drawn at once, {len(drawn[1])} in sweeps"
    return r


def array_expressions_case(exe, kind, seed):
    """Whole-array commands with some indices given, as in "c[2] += 2*(a[1]*b)", used the
    sizes of the wrong indices, and "c += a*b" added the factors. Compared with Python."""
    rand = random.Random(f"{kind}{seed}")
    script, wanted = [], {}

    def names(name, shape):
        return [name + "".join(f"[{i}]" for i in index)
                for index in itertools.product(*(range(1, n + 1) for n in shape))]

    def array(name, shape):
        """Define an array with up to two indices more; return text, values and position of
        a part of it that has the given shape, and all its values."""
        fixed = [rand.randint(1, 3) for _ in range(rand.choice((0, 1, 2)))]
        at = [rand.randrange(n) for n in fixed]
        size, start = math.prod(shape), 0
        for n, i in zip(fixed, at):
            start = start * n + i
        values = [rand.choice((-7, -3, -2, 1, 2, 4, 5)) for _ in range(math.prod(fixed) * size)]
        script.append(f"define {name} {rand.choice(('real', 'real', 'integer'))}"
                      + "".join(f"[{n}]" for n in (*fixed, *shape)))
        script.extend(f"{n} := {v}" for n, v in zip(names(name, (*fixed, *shape)), values))
        start *= size
        return (name + "".join(f"[{i + 1}]" for i in at), values[start:start + size], start,
                values, names(name, (*fixed, *shape)))

    def sizes(low, high):
        return tuple(rand.randint(1, 4) for _ in range(rand.randint(low, high)))

    for k in range(25):
        if kind in ("product", "dot"):
            inner = rand.randint(1, 4)
            left, right = ((), ()) if kind == "dot" else (sizes(0, 2), sizes(1, 2))
            a, b = array(f"aa{k}", (*left, inner)), array(f"bb{k}", (inner, *right))
            shape, columns = left + right, math.prod(right)
            result = [sum(a[1][i * inner + m] * b[1][m * columns + j] for m in range(inner))
                      for i in range(math.prod(left)) for j in range(columns)]
            text = f"{a[0]}*{b[0]}"
        else:
            shape = sizes(1, 3)
            a, b = array(f"aa{k}", shape), array(f"bb{k}", shape)
            text, result = {"copy": (a[0], a[1]), "scaled": (f"3*{a[0]}", [3 * x for x in a[1]]),
                            "sum": (f"{a[0]}+{b[0]}", [x + y for x, y in zip(a[1], b[1])]),
                            "difference": (f"{a[0]}-{b[0]}", [x - y for x, y in zip(a[1], b[1])]),
                            }[kind]
        if kind == "dot":
            script.append(f'printf "@@ST e{k} %.17g\\n",{text}')
            wanted[k] = (text, result)
            continue
        if kind != "copy" and k % 2:  # needs a temporary array
            text, result = f"2*({text})", [2 * x for x in result]
        c = array(f"cc{k}", shape)
        op = rand.choice((":=", "+=", "-=", "*="))
        change = {":=": lambda x, y: y, "+=": lambda x, y: x + y, "-=": lambda x, y: x - y,
                  "*=": lambda x, y: x * y}[op]
        after = list(c[3])
        after[c[2]:c[2] + len(result)] = map(change, c[1], result)
        script.append(f"{c[0]} {op} {text}")
        for n, (name, _) in enumerate(zip(c[4], after)):
            script.append(f'printf "@@ST e{k}_{n} %.17g\\n",{name}')
        wanted[k] = (f"{c[0]} {op} {text}", after)
    r = evolver(exe, SAMPLES / "cube.fe", "\n".join(script) + "\n")
    yield "survives", r.ended, r.why()
    states = {m[1]: float(m[2]) for m in re.finditer(r"@@ST (e\S+) ([-+.\de]+)\n", r.out)}
    wrong = [text for k, (text, values) in wanted.items()
             if [states.get(f"e{k}" if kind == "dot" else f"e{k}_{n}")
                 for n in range(len(values))] != values]
    yield "values", not wrong, f"{len(wrong)} of {len(wanted)} wrong: {wrong[:3]}"
    return r


def array_mismatch_case(exe):
    """Results that do not fit the left side are refused, and leave it alone."""
    script = ("define aa real[2][3]\ndefine bb real[3][4]\ndefine cc real[2][3]\ndefine dd real[3]\n"
              "aa := 1; bb := 1; cc := 5; dd := 5\n")
    bad = {"columns": "cc := aa*bb", "indices": "dd := aa*bb", "factors": "cc := 2*(bb*aa)",
           "sum": "dd := aa+aa", "scaled": "dd := 3*aa", "copy": "dd := aa"}
    for name, command in bad.items():
        script += mark(name) + command + "\n" + mark("end_" + name)
    r = evolver(exe, SAMPLES / "cube.fe", script
                + 'printf "@@ST left %g %g %g\\n",cc[1][1],cc[2][3],dd[3]\n')
    yield "survives", r.ended, r.why()
    for name in bad:
        yield name, "ERROR" in r.between(name, "end_" + name), r.between(name, "end_" + name)[-300:]
    yield "left", *close(r.state("left"), [5, 5, 5], 0)
    return r


def array_dot_energy_case(exe, factors, value):
    """Dot products of rows of arrays in an energy crashed when its forces were needed."""
    head = ("define rv real[2][3] = {{1,2,3},{4,5,6}}\ndefine rw real[2][3] = {{7,8,9},{10,11,12}}\n"
            "define iv integer[2][3] = {{1,2,3},{4,5,6}}\ndefine ru real[3] = {1,2,3}\n"
            "quantity dots energy method vertex_scalar_integral global\n"
            f"scalar_integrand: x^2*({factors})/2 + y^2 + z^2\n")
    points = "vertices\n1 2 1 0\n2 0 1 1\n3 1 0 1\nedges\n1 1 2\n2 2 3\n3 3 1\nfaces\n1 1 2 3 tension 0\n"
    with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
        model = Path(tmp) / "dots.fe"
        model.write_text(head + points)
        r = evolver(exe, model, 'printf "@@ST value %.17g\\n",dots.value\nm .001\ng\n'
                    'printf "@@ST moved %.17g %.17g\\n",vertex[1].x,vertex[3].x\nhessian_normal off\nhessian\n'
                    'printf "@@ST least %.17g\\n",sum(vertex,x^2+y^2+z^2)\n')
    yield "survives", r.ended, r.why()
    yield "value", *close(r.state("value"), [value * 5 / 2 + 4], 1e-12)
    yield "force", *close(r.state("moved"), [2 - .002 * value, 1 - .001 * value], 1e-12)
    yield "hessian", *close(r.state("least"), [0], 1e-20)
    return r


def written_model(exe, text, script, **kwargs):
    """evolver() for a datafile given as text."""
    with tempfile.TemporaryDirectory(prefix="evmodel_") as tmp:
        model = Path(tmp) / "model.fe"
        model.write_text(text)
        return evolver(exe, model, script, **kwargs)


def derivatives_case(exe, group, stiffness=30, step=1e-3):
    """Forces and Hessians of energies given by formulas, against numerical derivatives of the
    same formulas in Python. Each formula has its own vertices. A stiff spring to where a vertex
    starts does not change the forces, but keeps the Hessian far from singular."""
    text, vertices, wanted, later = formulas.DEFINITIONS, [], [], ""
    command = group in formulas.COMMAND_GROUPS  # defined after the surface is loaded
    for formula, python, *points in (formulas.COMMAND_GROUPS[group] if command
                                     else formulas.FORMULAS[group]):
        for p in (points[0] if points else formulas.POINTS):
            n = len(vertices) + 1
            spring = "+".join(f"({x}-({v}))^2" for x, v in zip("xyz", p))
            quantity = (f"quantity quant{n} energy method vertex_scalar_integral\n"
                        f"scalar_integrand: ({formula}) + {stiffness / 2}*({spring})\n")
            if command:
                later += ("define " + quantity.replace("\n", " ", 1)
                          + f"set vertex quantity quant{n} where id == {n}\n")
            else:
                text += quantity
            vertices.append(f"{n} {p[0]} {p[1]} {p[2]} at .7{'' if command else f' quant{n}'}\n")
            wanted.append((formula, p, *formulas.derivatives(python, p)))
    count = len(vertices)
    def numbered(s):
        return re.sub(r"@(\d)", lambda m: str(count + int(m.group(1))), s)
    ref = {k: numbered(v) for k, v in formulas.REFERENCE.items()} if group in ("elements", "subtypes") else {}
    later = numbered(later)
    text += ("vertices\n" + "".join(vertices) + ref.get("vertices", "") + "edges\n"
             + "".join(f"{i} {i} {i % count + 1} tension 0\n" for i in range(1, count + 1))
             + ref.get("edges", ""))
    text += "read\n" + formulas.SETTINGS
    if group == "calls":
        text += "calls := 0\n" + formulas.FUNCTIONS
    text += later
    show = "".join(f'printf "@@ST v{i} %.17g %.17g %.17g\\n",'
                   f"vertex[{i}].x,vertex[{i}].y,vertex[{i}].z\n" for i in range(1, count + 1))
    forces = written_model(exe, text, f"hessian_normal off\nm\n{step}\ng\n" + show)
    newton = written_model(exe, text, "hessian_normal off\nhessian\n" + show)
    for r, name in ((forces, "forces"), (newton, "Hessian")):
        yield f"survives the {name}", r.ended, r.why()
        err = re.search(r"ERROR:? \d+.*", r.out)
        yield f"no error in the {name}", not err, err.group(0) if err else ""
        wrong = []
        for i, (formula, p, gradient, hessian) in enumerate(wanted, 1):
            after = r.state(f"v{i}")
            if after is None:
                wrong.append(f"{formula}: no result")
                continue
            if r is forces:
                got, limit = [(a - b) / step for a, b in zip(p, after)], 1e-6
            else:
                got, limit = [a - b for a, b in zip(p, after)], 1e-8
                gradient = formulas.solve([[h + stiffness * (i == j) for j, h in enumerate(row)]
                                           for i, row in enumerate(hessian)], gradient)
            error = max(abs(a - b) for a, b in zip(got, gradient))
            if not error <= limit:
                wrong.append(f"{formula} at {p}: off by {error:.2g}")
        yield f"{name} match numerical derivatives", not wrong, "; ".join(wrong)
    forces.out += newton.out
    return forces


COMPOUND_MODEL = """method_instance m1 method vertex_scalar_integral global
scalar_integrand: x*y+z
method_instance m2 method vertex_scalar_integral global
scalar_integrand: x*x-y*z
quantity comp energy function {}
quantity spring energy method vertex_scalar_integral global
scalar_integrand: 15*(x*x+y*y+z*z)
constraint 1
formula: z = 1.13
vertices
1 .81 .63 .57
2 .47 .92 1.13 constraint 1
3 2 2 2 fixed
edges
1 1 2 tension 0
2 2 3 tension 0
read
"""
COMPOUND_FIXED = (2, 2, 2)


def compound_case(exe, formula, python, sparse, step=1e-3):
    """Forces and Hessian of an energy that is a formula in the values of method instances,
    against numerical derivatives. Vertex 1 is free, vertex 2 moves on a plane and vertex 3 is
    fixed, but the methods are global, so they include it. function_quantity_sparse on, the
    default, adds the Hessian as a low-rank update; off, as ordinary entries."""
    start = [.81, .63, .57, .47, .92]  # vertex 2 has z = 1.13

    def energy(p):
        m1 = m2 = spring = 0
        for x, y, z in ((p[0], p[1], p[2]), (p[3], p[4], 1.13), COMPOUND_FIXED):
            m1 += x * y + z
            m2 += x * x - y * z
            spring += 15 * (x * x + y * y + z * z)
        return eval(python, {**formulas.NAMES, "m1": m1, "m2": m2}) + spring

    gradient, hessian = formulas.gradient_hessian(energy, start)
    newton = [a - d for a, d in zip(start, formulas.solve(hessian, gradient))]
    show = ('printf "@@ST {} %.17g %.17g %.17g %.17g %.17g %.17g\\n",vertex[1].x,vertex[1].y,'
            'vertex[1].z,vertex[2].x,vertex[2].y,vertex[2].z\n').format
    mode = f"function_quantity_sparse {'on' if sparse else 'off'}\nhessian_normal off\n"
    r = written_model(exe, COMPOUND_MODEL.format(formula),
                      mode + f"m\n{step}\ng\n" + show("forces")
                      + "".join(f"vertex[{(i // 3) + 1}].{'xyz'[i % 3]} := {v}\n"
                                for i, v in enumerate(start))
                      + "hessian\n" + show("newton"))
    yield "survives", r.ended, r.why()
    err = re.search(r"ERROR:? \d+.*", r.out)
    yield "no error", not err, err.group(0) if err else ""
    for label, want, limit in (("forces", [a - step * g for a, g in zip(start, gradient)], 1e-9),
                               ("newton", newton, 1e-7)):
        got = r.state(label)
        if got is None:
            yield label, False, "no result"
            continue
        yield label, *close(got, want + [1.13], limit)
    return r


BOUNDARY_PARAMETER = """boundary 1 parameters 1
x1: cos(p1)
x2: sin(p1)
x3: 0.3*p1
quantity qq energy method vertex_scalar_integral global
scalar_integrand: {}
vertices
1 0.5 boundary 1
2 2 0 0 fixed
edges
1 1 2 tension 0
read
"""


def boundary_parameter_case(exe, script):
    """An energy with the boundary parameter p1 in its formula. On this boundary p1 = z/0.3,
    so the same energy written with z must give the same motion. Evolver cannot differentiate
    p1, so it may also refuse with an error and leave the vertex where it was."""
    show = 'printf "@@ST end %.17g %.17g\\n",vertex[1].p1,total_energy\n'
    with_p1 = written_model(exe, BOUNDARY_PARAMETER.format("2*(p1-1.2)^2+0.1*x"), script + show)
    with_z = written_model(exe, BOUNDARY_PARAMETER.format("2*(z/0.3-1.2)^2+0.1*x"), script + show)
    for r, form in ((with_p1, "p1"), (with_z, "z")):
        yield f"survives with {form}", r.ended, r.why()
    want, got = with_z.state("end"), with_p1.state("end")
    err = re.search(r"ERROR:? \d+.*", with_p1.out)
    if err:
        yield "refused without moving", got is not None and abs(got[0] - 0.5) < 1e-15, f"{err.group(0)}; p1 {got}"
    else:
        yield "same motion as with z", got is not None and want is not None and close(got, want, 1e-9)[0], \
              f"p1 and energy {got}, with z {want}"
    return with_p1


def method_refused_case(exe, name):
    """A method that must be refused for this surface, in a datafile and by command."""
    surface, head, setup, method = quantity_methods.CASES[name]
    make = quantity_methods.SURFACES[surface][0]
    error = f"ERROR {quantity_methods.REFUSED[name]}"
    load = written_model(exe, make(head), "")
    yield "load refused", error in load.out and load.rc == 0, load.why()
    r = written_model(exe, make(""), "recalc\n" + mark("CMD") + head.rpartition("quantity")[1]
                      .join(["define ", head.rpartition("quantity")[2]]) + "print probe.value\n"
                      + mark("CMDEND") + "g\n" + state("after"))
    yield "survives", r.ended, r.why()
    yield "define refused", error in r.between("CMD", "CMDEND"), f"no {error}"
    yield "later commands work", r.state("after") is not None, "no state after g"
    return r


def quantity_method_case(exe, name):
    """A quantity method's forces against the slope of its energy along a direction, and its
    Hessian against the change of its forces along the step that hessian takes: that change is
    the Hessian times the step, which must be minus the gradient. Methods without a Hessian must
    stop hessian with an error."""
    surface, head, setup, method = quantity_methods.CASES[name]
    make, dim = quantity_methods.SURFACES[surface]
    direction = quantity_methods.DIRECTIONS.get(surface, quantity_methods.DIRECTION)
    h = eps = quantity_methods.STEPS.get(surface, 1e-6)
    if name in quantity_methods.REFUSED:
        return (yield from method_refused_case(exe, name))
    r = written_model(exe, make(head), quantity_methods.script(
        setup, dim, direction, h, eps, radial=surface in quantity_methods.RADIAL))
    yield "survives", r.ended, r.why()
    before, _, rest = r.out.partition("@@HESSIAN")
    during = rest.partition("@@STEPPED")[0]
    err = re.search(r"ERROR:? \d+.*", before)
    yield "loads and evaluates", not err, err.group(0) if err else ""

    def rows(tag):
        return {int(m.group(1)): [float(v.strip("()")) for v in m.group(2).split()]
                for m in re.finditer(rf"@@{tag} (\d+) (.*)", r.out)}
    start, along = rows("F0"), rows("D")
    ends = [re.search(rf"@@{tag} (\S+)", r.out) for tag in ("EP", "EM")]
    if not start or not all(ends):
        yield "forces", False, "no forces or energies"
        return r
    slope = (float(ends[0].group(1).strip("()")) - float(ends[1].group(1).strip("()"))) / (2 * h)
    work = -sum(f * d for v in start for f, d in zip(start[v], along[v]))
    yield ("forces", abs(slope - work) <= 1e-6 * max(abs(slope), abs(work), 1e-12),
           f"slope of the energy {slope:.10g}, from the forces {work:.10g}")

    err = re.search(r"ERROR:? \d+.*", during)
    if method in quantity_methods.NO_HESSIAN or name in quantity_methods.NO_HESSIAN_CASES:
        yield "Hessian refused", bool(err), "hessian did not stop"
        return r
    if err:
        yield "Hessian", False, err.group(0)
        return r
    plus, minus = rows("FP"), rows("FM")
    change = {v: [-(p - m) / (2 * eps) for p, m in zip(plus.get(v, [math.nan] * dim),
                                                     minus.get(v, [math.nan] * dim))] for v in start}
    want = start
    if surface in quantity_methods.RADIAL:
        # v_force is the force before projecting to the sphere, so compare the parts tangent
        # to it, with the term from the curvature of the sphere: with n the unit normal and R
        # the radius, P(H s) + (F.n/R) s = P F.
        want, got = {}, {}
        for v, row in rows("X").items():
            x, s = row[:dim], row[dim:]
            radius = math.sqrt(sum(c * c for c in x))
            n = [c / radius for c in x]

            def tangent(u, n=n):
                return [a - sum(b * c for b, c in zip(u, n)) * c for a, c in zip(u, n)]
            fn = sum(a * b for a, b in zip(start[v], n))
            want[v] = tangent(start[v])
            got[v] = [a + fn / radius * b for a, b in zip(tangent(change[v]), s)]
        change = got
    scale = max((abs(f) for v in want for f in want[v]), default=0) or 1
    worst = max((abs(c - f) for v in want for c, f in zip(change.get(v, [math.nan] * dim), want[v])),
                default=math.nan)
    yield ("Hessian", worst <= 1e-5 * scale,
           f"Hessian times step differs from the gradient by {worst / scale:.2g} of the largest force")
    return r


def linear_metric_case(exe, shape, model):
    """Eigenvalues with linear_metric in the quadratic and Lagrange models, against those of
    finite elements and of the smooth problem; see EIGEN in methods.py."""
    text, setup, smooth, p2 = quantity_methods.EIGEN[shape]
    r = written_model(exe, text, setup + "recalc\n" + quantity_methods.EIGEN_MODELS[model]
                      + f"hessian_normal on\nlinear_metric on\nritz(0,{len(smooth)})\n")
    yield "survives", r.ended, r.why()
    err = re.search(r"ERROR:? \d+.*", r.out)
    yield "no error", not err, err.group(0) if err else ""
    got = [float(v) for v in re.findall(r"^\s*\d+\.\s+(\S+)", r.out, re.M)][:len(smooth)]
    if len(got) < len(smooth):
        yield "eigenvalues", False, f"only {got}"
        return r
    if model != "lagrange3":
        yield ("those of P2 elements",
               all(abs(g - w) <= 1e-8 * w for g, w in zip(got, p2)), f"{got}, want {p2}")
    else:
        yield ("above the smooth ones", all(g >= w * (1 - 1e-9) for g, w in zip(got, smooth)),
               f"{got}, smooth {smooth}")
        yield ("closer than P2", abs(got[0] - smooth[0]) < 0.5 * abs(p2[0] - smooth[0]),
               f"lowest {got[0]}, P2 {p2[0]}, smooth {smooth[0]}")
    return r


# Hessian tools beyond plain hessian: eigenvalue commands, saddle, optimizing parameters,
# dirichlet and sobolev, and one-sided constraints with fixed volume.

def string_eigenvalues(mix, n=8):
    """Eigenvalues of the straight string of n edges with hessian_normal and linear_metric:
    the Hessian is tridiag(-1,2,-1)/h and the metric mixes the lumped and the consistent mass
    matrix, so the eigenvectors are sin(k pi x) and the eigenvalues have a closed form."""
    h = 1 / n
    out = []
    for k in range(1, n):
        c = math.cos(k * math.pi * h)
        out.append(2 * (1 - c) / h / (h * ((1 - mix) + mix * (2 + c) / 3)))
    return out


def eigen_numbers(text):
    """Numbers from lines '  1.   value' (ritz) or '1   value' (lanczos)."""
    return [float(v) for v in re.findall(r"^\s*\d+\.?\s+(-?\d+\.\d+(?:e[-+]?\d+)?)\s*$", text, re.M)]


def eigen_counts(text):
    return [tuple(int(v) for v in m) for m in re.findall(r"Eigencounts:\s+(\d+) <,\s+(\d+) ==,\s+(\d+) >", text)]


def eigen_commands_case(exe, mix):
    """ritz, lanczos, eigenprobe and saddle on the straight string, against the closed form."""
    want = string_eigenvalues(mix)
    script = (f"hessian_normal on\nlinear_metric on\nlinear_metric_mix := {mix}\n"
              + mark("ritz") + f"ritz(0,{len(want)})\n" + mark("ritz100") + "ritz(100,2)\n"
              + mark("lanczos") + "lanczos 100\n" + mark("lanczos4") + "lanczos(100,4)\n"
              + mark("probe") + "eigenprobe 50\n" + mark("iterate") + "eigenprobe(50,20)\n"
              + mark("saddle") + "saddle\n" + mark("done"))
    r = written_model(exe, quantity_methods.line("", 8), script)
    yield "survives", r.ended, r.why()
    err = re.search(r"ERROR:? \d+.*", r.out)
    yield "no error", not err, err.group(0) if err else ""

    def agree(got, wanted, tol=1e-9):
        return (len(got) == len(wanted)
                and all(abs(g - w) <= tol * max(1, abs(w)) for g, w in zip(got, wanted)))

    got = eigen_numbers(r.between("ritz", "ritz100"))
    yield "ritz, all", agree(got, want), f"{got}, want {want}"
    near = sorted(sorted(want, key=lambda v: abs(v - 100))[:2])
    got = sorted(eigen_numbers(r.between("ritz100", "lanczos")))
    yield "ritz near 100", agree(got, near, 1e-8), f"{got}, want {near}"
    # lanczos does no reorthogonalization, so with the Krylov space as large as the whole
    # space ghost values come in (at mix 1, -59.5); the one nearest the probe stays exact.
    nearest = min(want, key=lambda v: abs(v - 100))
    for label, last in (("lanczos", "lanczos4"), ("lanczos(100,4)", "probe")):
        got = eigen_numbers(r.between(label.partition("(")[0] if label == "lanczos" else "lanczos4", last))
        tol = 1e-9 if label == "lanczos" else 1e-2  # four Lanczos steps only approximate it
        yield (f"{label}, nearest 100", bool(got) and abs(got[0] - nearest) <= tol * nearest,
               f"{got[:1]}, want {nearest}")
    below = sum(v < 50 for v in want)
    counts = eigen_counts(r.between("probe", "iterate"))
    yield "eigenprobe counts", counts == [(below, 0, len(want) - below)], f"{counts}"
    last = re.findall(r"ev =\s+(\S+)", r.between("iterate", "saddle"))
    nearest = min(want, key=lambda v: abs(v - 50))
    yield ("inverse iteration", bool(last) and abs(float(last[-1]) - nearest) <= 1e-8 * nearest,
           f"{last[-1:] }, want {nearest}")
    m = re.search(r"Lowest eigenvalue (\S+)\. Not a saddle point", r.between("saddle", "done"))
    yield ("saddle refuses a minimum", bool(m) and abs(float(m.group(1)) - want[0]) <= 1e-8 * want[0],
           m.group(0) if m else "no message")
    return r


def hessian_menu_eigen_case(exe):
    """The eigenvalue choices of hessian_menu on the straight string, and its dump files:
    the Hessian, the metric, and the factors of the last shifted matrix, H - 100 M."""
    want = string_eigenvalues(0.5)
    with tempfile.TemporaryDirectory(prefix="evdump_") as d:
        menu = ("1\nE\nF\n300\n0\nP\n50\n100\n\nV\n50\n30\nZ\n100\n2\nX\n1\nL\nR\n"
                f"D\n{d}/h\nK\n{d}/k.m\nhh\n8\n{d}/w.txt\n0\n")
        r = written_model(exe, quantity_methods.line("", 8),
                          "hessian_normal on\nlinear_metric on\nhessian_menu\n" + menu)
        files = {p.name: p.read_text() for p in Path(d).iterdir()}
    yield "survives", r.ended, r.why()
    low = [float(v) for v in re.findall(r"Lowest eigenvalue (\S+)", r.out)]
    yield ("E and F give the lowest", len(low) == 2 and all(abs(v - want[0]) <= 1e-8 * want[0] for v in low),
           f"{low}, want {want[0]}")
    counts = eigen_counts(r.out)
    yield "P counts", counts[:2] == [(2, 0, 5), (3, 0, 4)], f"{counts[:2]}"
    ev = re.findall(r"ev =\s+(\S+)", r.out)
    yield "V converges", bool(ev) and abs(float(ev[-1]) - want[1]) <= 1e-8 * want[1], f"{ev[-1:]}, want {want[1]}"
    z = sorted(eigen_numbers(r.out.partition("Number of eigenvalues: ")[2].partition("Iterations")[0]))
    yield ("Z near 100", len(z) == 2 and all(abs(a - b) <= 1e-8 * b for a, b in zip(z, [want[2], want[3]])),
           f"{z}, want {[want[2], want[3]]}")
    lanczos = re.findall(r"(?:^|: )\d+\s+(\d+\.\d+)$", r.out, re.M)
    got = sorted(float(v) for v in lanczos)
    yield ("L and R give all", len(got) == 14 and all(abs(a - b) <= 1e-9 * b for a, b in
                                                      zip(got, sorted(want + want))), f"{got}")

    def entries(name):
        return [(int(i) - 1, int(j) - 1, float(v)) for i, j, v in
                (l.split() for l in files.get(name, "").splitlines() if l.strip())]

    n, h = 7, 1 / 8
    H = [[0.0] * n for _ in range(n)]
    M = [[0.0] * n for _ in range(n)]
    for i, j, v in entries("h_H.dat"):
        H[i][j] = H[j][i] = v
    for i, j, v in entries("h_M.dat"):
        M[i][j] = M[j][i] = v
    yield ("dumped Hessian", all(abs(H[i][j] - (2 / h if i == j else -1 / h if abs(i - j) == 1 else 0))
                                 < 1e-12 for i in range(n) for j in range(n)), f"{H[0][:3]}")
    yield ("dumped metric", all(abs(M[i][j] - (5 * h / 6 if i == j else h / 12 if abs(i - j) == 1 else 0))
                                < 1e-12 for i in range(n) for j in range(n)), f"{M[0][:3]}")
    L = [[0.0] * n for _ in range(n)]
    for i, j, v in entries("h_L.dat"):
        L[j][i] = v  # the file holds the transpose
    D = [[0.0] * n for _ in range(n)]
    for i, j, v in entries("h_D.dat"):
        D[i][j] = v
    P = [int(v) - 1 for v in files.get("h_P.dat", "").split()]
    if len(P) == n:
        LD = [[sum(L[i][k] * D[k][j] for k in range(n)) for j in range(n)] for i in range(n)]
        worst = max(abs(sum(LD[i][k] * L[j][k] for k in range(n))
                        - (H[P[i]][P[j]] - 100 * M[P[i]][P[j]])) for i in range(n) for j in range(n))
    else:
        worst = float("inf")
    yield "dumped factors give H - 100 M", worst < 1e-10, f"largest difference {worst:.3g}"
    sol = [float(v) for v in files.get("h_solution.dat", "").split()]
    shape = [math.sin(3 * math.pi * (k + 1) * h) for k in range(n)]
    ratio = [s / w for s, w in zip(sol, shape) if abs(w) > 0.1]
    yield ("picked Ritz vector is sin(3 pi x)", len(sol) == n and max(ratio) - min(ratio) < 1e-8,
           f"{sol}")
    math_text = files.get("k.m", "")
    pairs = re.findall(r"\{(\d+),(\d+)\}->(-?[\d.]+)", math_text.partition("hhM")[0])
    yield ("Mathematica dump", sorted((int(i) - 1, int(j) - 1, float(v)) for i, j, v in pairs)
           == sorted(entries("h_H.dat")), f"{len(pairs)} Hessian entries")
    head = files.get("w.txt", "").splitlines()[:6]
    yield ("write_hessian", head[:3] == ["2 space dimension", "7 rows", "13 entries"]
           and head[5:6] == ["0 constraints"], f"{head}")
    return r


def hessian_menu_choices_case(exe):
    """Less used choices of hessian_menu. X takes a Ritz vector by number or as a combination
    such as "2 v1 - v2", a missing coefficient being 1 (it was taken as 0), and refuses
    number 0, which once read before the vectors. On the cube with its fixed volume the
    constraint matrix dumped by D must be the same with sparse and dense constraints, and the
    debug printing of choice 9 must work with sparse, dense and augmented constraints. Choices
    that need step 1 must say so, and YSMP factoring with a constraint must be refused."""
    with tempfile.TemporaryDirectory(prefix="evritz_") as d:
        picks = ["1", "2", "v1", "v2", "2 v1 - v2", "-v2+0.5v1", "0", "v0", "v3"]
        menu = "1\nZ\n100\n2\n" + "".join(f"X\n{p}\nD\n{d}/x{i}\n" for i, p in enumerate(picks)) + "q\n"
        r = written_model(exe, quantity_methods.line("", 8),
                          "hessian_normal on\nlinear_metric on\nhessian_menu\n" + menu)
        sol = {}
        for i in range(len(picks)):
            f = Path(d) / f"x{i}_solution.dat"
            sol[picks[i]] = [float(v) for v in f.read_text().split()] if f.exists() else None
    yield "ritz/survives", r.ended, r.why()
    v1, v2 = sol["1"], sol["2"]
    yield "ritz/numbers", v1 is not None and v2 is not None and len(v1) == 7 and max(map(abs, v1)) > 0.05, f"{v1}"
    if v1 and v2:
        for pick, want in (("v1", v1), ("v2", v2), ("2 v1 - v2", [2 * a - b for a, b in zip(v1, v2)]),
                           ("-v2+0.5v1", [0.5 * a - b for a, b in zip(v1, v2)])):
            got = sol[pick]
            yield (f"ritz/{pick}", got is not None and all(abs(a - b) < 1e-12 for a, b in zip(got, want)),
                   f"{got}, expected {want}")
    yield "ritz/bad numbers refused", r.out.count("Invalid eigenvector number") == 3, \
        f"{r.out.count('Invalid eigenvector number')} refusals of 3"
    # A refused number leaves the direction as it was; a refused combination, which has
    # already overwritten part of it, leaves none, so nothing is dumped as the solution.
    yield "ritz/refused number keeps the direction", sol["0"] == sol["-v2+0.5v1"], f"{sol['0']}"
    yield "ritz/refused combination leaves none", sol["v0"] is None and sol["v3"] is None, \
        str({p: sol[p] is not None for p in ("v0", "v3")})

    prepare = "r\nset vertex z z*1.1+0.02*x\ng 2\n"
    with tempfile.TemporaryDirectory(prefix="evcon_") as d:
        dumps = {}
        for mode in ("on", "off"):
            r = written_model(exe, datafiles.CUBE, prepare + f"sparse_constraints {mode}\n"
                              f"hessian_menu\n1\n2\n3\nD\n{d}/{mode}\nq\n")
            yield f"constraint_dump/{mode}/survives", r.ended, r.why()
            f = Path(d) / f"{mode}_C.dat"
            dumps[mode] = sorted((int(i), int(j), round(float(v), 12)) for i, j, v in
                                 (l.split() for l in f.read_text().splitlines())) if f.exists() else None
    yield ("constraint_dump/sparse and dense agree", dumps["on"] is not None and len(dumps["on"]) > 10
           and dumps["on"] == dumps["off"], f"{len(dumps['on'] or [])} and {len(dumps['off'] or [])} entries")

    for mode in ("", "sparse_constraints off\n", "augmented_hessian on\n"):
        name = mode.split("\n")[0].replace(" ", "_") or "default"
        r = written_model(exe, datafiles.CUBE, prepare + mode + "hessian_menu\n9\n1\n2\n3\n9\nq\n")
        yield f"debug/{name}/survives", r.ended, r.why()
        yield f"debug/{name}/prints", "N = " in r.out and "Hessian debug OFF" in r.out, ""

    r = written_model(exe, quantity_methods.line("", 8),
                      "hessian_menu\n2\n3\n4\nT\nZ\nX\nL\nE\nF\nP\nV\nC\nB\nR\nD\nq\n")
    yield "before_step_1/survives", r.ended, r.why()
    yield ("before_step_1/refused", r.out.count("Must do step 1 first") == 12
           and "Must do step Z first" in r.out and "Need to do step 1 first" in r.out,
           f"{r.out.count('Must do step 1 first')} of 12")
    r = written_model(exe, datafiles.CUBE, prepare + "hessian_menu\nY\n1\n2\n3\n")
    yield "ysmp_with_constraint/refused", "ERROR 2445" in r.out, "no ERROR 2445"


def _metric_sheet(simplex, bump=0.0, n=3):
    """A square sheet of 2 n^2 triangles with a fixed rim, flat or bulging by bump, in the
    soapfilm or the simplex model, with the same vertex numbers."""
    V = {(i, j): i * (n + 1) + j + 1 for i in range(n + 1) for j in range(n + 1)}
    tris = []
    for i in range(n):
        for j in range(n):
            a, b, c, d = V[(i, j)], V[(i + 1, j)], V[(i + 1, j + 1)], V[(i, j + 1)]
            tris += [(a, b, c), (a, c, d)]
    t = ("simplex_representation\n" if simplex else "") + "vertices\n" + "".join(
        f"{k} {i / n} {j / n} {bump * (i * (n - i) + j * (n - j)) / n / n}"
        f"{' fixed' if i in (0, n) or j in (0, n) else ''}\n" for (i, j), k in V.items())
    if simplex:
        return t + "faces\n" + "".join(f"{k} {a} {b} {c}\n" for k, (a, b, c) in enumerate(tris, 1))
    E = {}

    def edge(a, b):
        return -E[(b, a)] if (b, a) in E else E.setdefault((a, b), len(E) + 1)
    F = [[edge(a, b), edge(b, c), edge(c, a)] for a, b, c in tris]
    return (t + "edges\n" + "".join(f"{k} {a} {b}\n" for (a, b), k in E.items())
            + "faces\n" + "".join(f"{k} {' '.join(map(str, f))}\n" for k, f in enumerate(F, 1)))


def linear_metric_dump_case(exe):
    """The linear interpolation metric of the Hessian, as dumped by hessian_menu: in the simplex
    model it must be the soapfilm model's for the same sheet (it crashed, looking for
    facet-edges). hessian_normal_perp must not change it on a flat sheet, where facet and
    vertex normals agree, and must shrink its diagonal on a curved one. Optimizing parameters
    must be refused, and YSMP factoring replaced by minimal degree."""
    def metric(text, setup="", normal="off"):
        with tempfile.TemporaryDirectory(prefix="evmetric_") as d:
            r = written_model(exe, text, f"hessian_normal {normal}\nlinear_metric on\n{setup}"
                              f"hessian_menu\n1\nD\n{d}/m\nq\n", timeout=30)
            f = Path(d) / "m_M.dat"
            entries = sorted((int(i), int(j), float(v)) for i, j, v in
                             (l.split() for l in f.read_text().splitlines())) if f.exists() else None
        return entries, r

    def same(a, b):
        return (a is not None and b is not None and len(a) == len(b)
                and all(x[:2] == y[:2] and abs(x[2] - y[2]) < 1e-12 for x, y in zip(a, b)))
    for normal in ("off", "on"):
        film, _ = metric(_metric_sheet(False), normal=normal)
        simplex, r = metric(_metric_sheet(True), normal=normal)
        yield f"simplex/hessian_normal_{normal}/survives", r.ended, r.why()
        yield (f"simplex/hessian_normal_{normal}/same as soapfilm", film is not None and len(film) > 5
               and same(film, simplex), f"{len(film or [])} and {len(simplex or [])} entries")
    plain, _ = metric(_metric_sheet(False), normal="on")
    perp, _ = metric(_metric_sheet(False), "hessian_normal_perp on\n", normal="on")
    yield "perp/flat unchanged", same(plain, perp), f"{plain and plain[:2]} and {perp and perp[:2]}"
    plain, _ = metric(_metric_sheet(False, 0.8), normal="on")
    perp, _ = metric(_metric_sheet(False, 0.8), "hessian_normal_perp on\n", normal="on")
    diag = [(a[2], b[2]) for a, b in zip(plain or [], perp or []) if a[0] == a[1]]
    yield ("perp/curved diagonal smaller", len(diag) == 4 and all(0 < q < p - 1e-6 for p, q in diag),
           f"{diag}")
    _, r = metric("optimizing_parameter pp = 1\n" + _metric_sheet(False), normal="on")
    yield "optimizing_parameter refused", "ERROR 2444" in r.out, "no ERROR 2444"
    entries, r = metric(_metric_sheet(False), "ysmp\n", normal="on")
    yield ("ysmp replaced", "Using alternate minimal degree with linear interpolation metric" in r.out
           and entries is not None, r.why())


def hessian_menu_chebychev_case(exe):
    """Choices C and B print Rayleigh quotients, which must lie within the Hessian's spectrum."""
    n = 8
    spectrum = [2 * n * (1 - math.cos(k * math.pi / n)) for k in range(1, n)]
    r = written_model(exe, quantity_methods.line("", n),
                      "hessian_normal on\nhessian_menu\n1\nC\n100\n0\nB\n0\n")
    yield "survives", r.ended, r.why()
    q = [float(v) for v in re.findall(r"rayleigh\s+(\S+)", r.out)]
    yield ("Rayleigh quotients", len(q) >= 2 and all(spectrum[0] - 1e-8 <= v <= spectrum[-1] + 1e-8 for v in q),
           f"{len(q)} quotients from {min(q, default=0):.6g} to {max(q, default=0):.6g}, "
           f"spectrum {spectrum[0]:.6g} to {spectrum[-1]:.6g}")
    return r


SADDLE_STRING = ("quantity pull energy method vertex_scalar_integral global\n"
                 "scalar_integrand: -20*y^2+2000*y^4\n")


def saddle_energy(amplitude, n=8):
    """Energy of the string of SADDLE_STRING with y = amplitude*sin(pi x)."""
    h = 1 / n
    y = [amplitude * math.sin(math.pi * k * h) for k in range(n + 1)]
    return (sum(math.hypot(h, y[k + 1] - y[k]) for k in range(n))
            + sum(-20 * v * v + 2000 * v ** 4 for v in y))


def saddle_case(exe, metric, cap):
    """saddle on a straight string with a pull -20 y^2 + 2000 y^4 at each vertex: flat, it is a
    critical point whose lowest mode is sin(pi x), with eigenvalue 16 (1 - cos(pi/8)) - 40, or
    that over the mass 5.92388/48 with linear_metric. saddle must move along that mode, to where
    its parabola through the energies at steps 0, 1 and 2 (or the cap) puts the minimum."""
    n, h = 8, 1 / 8
    c = math.cos(math.pi * h)
    low = 2 * n * (1 - c) - 40
    if metric:
        low /= h * (5 + c) / 6
    show = "foreach vertex vv do printf \"@@Y %.17g %.17g\\n\",vv.x,vv.y\n" + energy("E")
    r = written_model(exe, quantity_methods.line(SADDLE_STRING, n),
                      ("linear_metric on\n" if metric else "") + mark("go")
                      + (f"saddle {cap}\n" if cap else "saddle\n") + show)
    yield "survives", r.ended, r.why()
    m = re.search(r"Lowest eigenvalue (\S+)\n", r.out)
    yield ("lowest eigenvalue", bool(m) and abs(float(m.group(1)) - low) <= 1e-9 * abs(low),
           f"{m.group(1) if m else None}, want {low}")
    pts = [(float(a), float(b)) for a, b in re.findall(r"@@Y (\S+) (\S+)", r.out)]
    amp = [y / math.sin(math.pi * x) for x, y in pts if 0.01 < x < 0.99]
    # lowest_eigenpair converges the eigenvalue far better than the eigenvector
    yield ("moves along sin(pi x)", len(amp) == n - 1 and max(amp) - min(amp) <= 1e-3 * abs(amp[0]),
           f"amplitudes {min(amp, default=0):.9g} to {max(amp, default=0):.9g}")
    if not amp:
        return r
    a = abs(sum(amp) / len(amp))
    step = re.search(r"stepsize (\S+)", r.out)
    if cap:
        yield "capped step", step is not None and float(step.group(1)) == cap, step.group(0) if step else ""
        unit = a / cap
    else:
        unit = a / abs(float(step.group(1))) if step else 0
        e0, e1, e2 = saddle_energy(0), saddle_energy(unit), saddle_energy(2 * unit)
        best = (e0 - e2 + 4 * (e1 - e0)) / 2 / (e0 * -1 + e1 * 2 + e2 * -1)
        yield ("parabola step", abs(best * unit - a) <= 1e-3 * a, f"amplitude {a}, parabola {best * unit}")
    ys = [0.0] + [y for x, y in pts if 0.01 < x < 0.99] + [0.0]
    want = (sum(math.hypot(h, ys[k + 1] - ys[k]) for k in range(n))
            + sum(-20 * v * v + 2000 * v ** 4 for v in ys))
    e = r.state("E")
    yield ("energy", e is not None and abs(e[0] - want) <= 1e-9 and e[0] < 1, f"{e}, want {want}")
    return r


OPTPARAM_ONE = """string
space_dimension 2
optimizing_parameter shift = 0.3
quantity q1 energy method vertex_scalar_integral global
scalar_integrand: 3*(x-shift)^2 + 2*(y-0.5*shift)^2 + 0.7*(x-shift)*(y-0.2) + 5*(shift-1)^2
vertices
1 0.2 0.1
2 0.6 -0.4
3 1.1 0.3
edges
1 1 2 tension 0
2 2 3 tension 0
"""

OPTPARAM_TWO = OPTPARAM_ONE.replace(
    "optimizing_parameter shift = 0.3\n",
    "optimizing_parameter shift = 0.3\noptimizing_parameter lift = 0.1\n").replace(
    "5*(shift-1)^2\n",
    "5*(shift-1)^2 + 4*(lift+0.3)^2 + 1.5*shift*lift + (y-lift)^2\n"
    "quantity sx fixed = 2.4 method vertex_scalar_integral global\n"
    "scalar_integrand: x + 0.5*y + 0.3*shift - 0.2*lift\n")


def quadratic_minimum(energy_fn, start, constraint=None):
    """Minimum of a quadratic energy, with at most one linear constraint, by one Newton step
    from derivatives by central differences, which are exact for quadratics."""
    n, e = len(start), 1e-3

    def shifted(z, i, d):
        z = list(z)
        z[i] += d
        return z

    def second(i, j):
        return sum(sa * sb * energy_fn(shifted(shifted(start, i, sa * e), j, sb * e))
                   for sa in (1, -1) for sb in (1, -1)) / (4 * e * e)

    rows = [[second(i, j) for j in range(n)] for i in range(n)]
    rhs = [-(energy_fn(shifted(start, i, e)) - energy_fn(shifted(start, i, -e))) / (2 * e) for i in range(n)]
    if constraint:
        grad = [(constraint(shifted(start, i, e)) - constraint(shifted(start, i, -e))) / (2 * e) for i in range(n)]
        rows = [rows[i] + [grad[i]] for i in range(n)] + [grad + [0.0]]
        rhs = rhs + [-constraint(start)]
    m = len(rhs)
    a = [rows[i] + [rhs[i]] for i in range(m)]
    for col in range(m):
        piv = max(range(col, m), key=lambda k: abs(a[k][col]))
        a[col], a[piv] = a[piv], a[col]
        for k in range(m):
            if k != col:
                f = a[k][col] / a[col][col]
                a[k] = [x - f * y for x, y in zip(a[k], a[col])]
    step = [a[i][m] / a[i][i] for i in range(m)]
    return [start[i] + step[i] for i in range(n)]


def optparam_energy(z, two):
    s, t = z[6], (z[7] if two else 0)
    total = 0.0
    for k in range(3):
        x, y = z[2 * k], z[2 * k + 1]
        total += 3 * (x - s) ** 2 + 2 * (y - 0.5 * s) ** 2 + 0.7 * (x - s) * (y - 0.2) + 5 * (s - 1) ** 2
        if two:
            total += 4 * (t + 0.3) ** 2 + 1.5 * s * t + (y - t) ** 2
    return total


def optparam_hessian_case(exe, two, how):
    """With optimizing parameters, the Hessian gets their rows by finite differences in
    optparamhess. The energy is quadratic in coordinates and parameters, and the fixed quantity
    linear, so one full Newton step must land on the minimum. hessian_normal is off, since
    moving vertices only along normals is a restricted step."""
    start = [0.2, 0.1, 0.6, -0.4, 1.1, 0.3, 0.3] + ([0.1] if two else [])
    if two:
        want = quadratic_minimum(lambda z: optparam_energy(z, True), start,
                                 lambda z: sum(z[2 * k] + 0.5 * z[2 * k + 1] + 0.3 * z[6] - 0.2 * z[7]
                                               for k in range(3)) - 2.4)
    else:
        want = quadratic_minimum(lambda z: optparam_energy(z, False), start)
    moves = {"hessian": "hessian\n", "menu": "hessian_menu\n1\n2\n3\n4\n1\n0\n",
             "seek": "hessian_menu\n1\n2\n3\nS\n0\n"}[how]
    pre = "g 1\n" if two else ""  # pressures for the fixed quantity
    params = "shift,lift" if two else "shift,0"
    show = (f'printf "@@ST P %.17g %.17g %.17g\\n",{params},total_energy\n'
            "foreach vertex vv do printf \"@@V %.17g %.17g\\n\",vv.x,vv.y\n")
    r = written_model(exe, OPTPARAM_TWO if two else OPTPARAM_ONE,
                      "hessian_normal off\n" + pre + moves + (moves if two else "") + show)
    yield "survives", r.ended, r.why()
    err = re.search(r"ERROR:? \d+.*", r.out)
    yield "no error", not err, err.group(0) if err else ""
    p = r.state("P")
    wanted = [want[6], want[7] if two else 0, optparam_energy(want, two)]
    yield "parameters and energy", p is not None and close(p, wanted, 1e-8)[0], f"{p}, want {wanted}"
    pts = [float(v) for pair in re.findall(r"@@V (\S+) (\S+)", r.out) for v in pair]
    yield "vertices", close(pts, want[:6], 1e-8)[0], f"{pts}, want {want[:6]}"
    return r


def optparam_restore_case(exe):
    """hessian_menu choice 7 must put back the coordinates and the parameter after a move."""
    show = 'printf "@@ST P %.17g %.17g\\n",shift,total_energy\n'
    r = written_model(exe, OPTPARAM_ONE, "hessian_normal off\nrecalc\n" + show.replace(" P ", " A ")
                      + "hessian_menu\n1\n2\n3\n4\n1\n7\n0\nrecalc\n" + show)
    yield "survives", r.ended, r.why()
    a, p = r.state("A"), r.state("P")
    yield "restored", a is not None and close(p, a, 1e-14)[0], f"{p}, before {a}"
    return r


BUMPY = "set vertex z 0.2*sin(pi*x)*sin(2*pi*y)+0.3*sin(3*pi*x)*sin(pi*y)*x where not fixed\nrecalc\n"
SHEET_MINIMUM = 1.000845  # about the area the 6 x 6 sheet approaches, by dirichlet, sobolev and g


def area_steps_case(exe, command, steps, first=None, final=None, mode=None):
    """dirichlet, sobolev, their seeks, and hessian in dirichlet_mode or sobolev_mode, on a bumpy
    sheet with its rim fixed. The area must never rise, and must approach the minimum. The modes
    run with hessian_normal off: moving only along normals, this sheet stalls near 1.064."""
    show = 'printf "@@A %.15g\\n",total_area\n'
    script = (BUMPY + show + (f"{mode} on\nhessian_normal off\n" if mode else "")
              + (command + "\n" + show) * steps
              + ('printf "@@ST M %d %d\\n",dirichlet_mode,sobolev_mode\n'))
    r = written_model(exe, quantity_methods.sheet("", 6), script)
    yield "survives", r.ended, r.why()
    err = re.search(r"ERROR:? \d+.*", r.out)
    yield "no error", not err, err.group(0) if err else ""
    areas = [float(v) for v in re.findall(r"@@A (\S+)", r.out)]
    yield ("area never rises", len(areas) == steps + 1
           and all(b <= a + 1e-12 for a, b in zip(areas, areas[1:])), f"{areas}")
    if first is not None and len(areas) > 1:
        yield "first step", areas[1] <= first, f"{areas[1]}, want at most {first}"
    if final is not None and areas:
        yield "approaches the minimum", areas[-1] - SHEET_MINIMUM <= final, \
            f"{areas[-1]}, minimum about {SHEET_MINIMUM}"
    if mode:
        want = [1, 0] if mode == "dirichlet_mode" else [0, 1]
        yield "mode on", r.state("M") == want, f"{r.state('M')}"
    return r


def area_refused_case(exe, model, command, code):
    """dirichlet and sobolev move only the vertices of plane triangles; elsewhere they must
    refuse, and leave the surface alone."""
    show = 'printf "@@ST A %.15g\\n",total_area\n'
    if model == "string":
        text, pre = quantity_methods.line("", 4), "set vertex y 0.1*sin(pi*x) where not fixed\nrecalc\n"
    else:
        text, pre = quantity_methods.sheet("", 4), quantity_methods.FIX_RIM + model + "\n"
    r = written_model(exe, text, pre + show.replace(" A ", " B ") + command + "\n" + show)
    yield "survives", r.ended, r.why()
    yield f"ERROR {code}", f"ERROR {code}" in r.out, ""
    yield "unchanged", r.state("A") == r.state("B"), f"{r.state('A')}, before {r.state('B')}"
    return r


def area_mode_toggle_case(exe):
    """dirichlet_mode and sobolev_mode exclude each other; sobolev_mode on used to switch
    dirichlet_mode instead, so it never came on."""
    show = 'printf "@@ST {} %d %d\\n",dirichlet_mode,sobolev_mode\n'
    r = written_model(exe, quantity_methods.sheet("", 2),
                      "sobolev_mode on\n" + show.format("S") + "dirichlet_mode on\n" + show.format("D")
                      + "sobolev_mode on\n" + show.format("S2") + "sobolev_mode off\n" + show.format("O"))
    yield "survives", r.ended, r.why()
    got = [r.state(k) for k in ("S", "D", "S2", "O")]
    yield "toggles", got == [[0, 1], [1, 0], [0, 1], [0, 0]], f"{got}"
    return r


def one_sided_bubble(ceiling):
    """A unit cube body of volume 1 whose bottom face lies on z >= 0, and with a ceiling its
    top face under z <= ceiling. Faces and edges carry the constraints so that refined vertices
    inherit them."""
    top = ceiling or 1
    on2 = " constraint 2" if ceiling else ""
    text = "constraint 1 nonnegative\nformula: z = 0\n"
    if ceiling:
        text += f"constraint 2 nonpositive\nformula: z = {ceiling}\n"
    text += "vertices\n" + "".join(f"{k + 1} {x} {y} 0 constraint 1\n"
                                   for k, (x, y) in enumerate(((0, 0), (1, 0), (1, 1), (0, 1))))
    text += "".join(f"{k + 5} {x} {y} {top}{on2}\n" for k, (x, y) in enumerate(((0, 0), (1, 0), (1, 1), (0, 1))))
    text += "edges\n" + "".join(f"{k} {k} {k % 4 + 1} constraint 1\n" for k in range(1, 5))
    text += "".join(f"{k} {k} {(k - 4) % 4 + 5}{on2}\n" for k in range(5, 9))
    text += "".join(f"{k + 8} {k} {k + 4}\n" for k in range(1, 5))
    text += ("faces\n1 1 10 -5 -9\n2 2 11 -6 -10\n3 3 12 -7 -11\n4 4 9 -8 -12\n"
             f"5 5 6 7 8{on2}\n6 -4 -3 -2 -1 constraint 1\nbodies\n1 1 2 3 4 5 6 volume 1\n")
    return text


def one_sided_case(exe, ceiling):
    """One-sided constraints with a fixed volume. On the floor alone the bubble lifts off and
    rounds into a sphere. Squeezed between plates 0.7 apart it presses on both; the volume
    restoration used to move vertices pulled off a plate with coefficients found while they
    were held, so it overshot, and the volume swung between 1 and 0.94 for good."""
    show = ('printf "@@ST R %.15g %.15g %.15g %.15g\\n",total_area,body[1].volume,'
            'min(vertex,z),max(vertex,z)\n')
    script = "g 20\nr\ng 50\nr\ng 100\n" + mark("refined") + "g 20\n" + show
    r = written_model(exe, one_sided_bubble(ceiling), script, timeout=300)
    yield "survives", r.ended, r.why()
    late = r.between("refined")
    yield "volume converges", "WARNING 1055" not in late, \
        (re.search(r"WARNING 1055.*", late) or [""])[0]
    s = r.state("R")
    if s is None:
        yield "state", False, "not printed"
        return r
    area, volume, low, high = s
    yield "volume", abs(volume - 1) <= 1e-4, f"{volume}"
    yield "within the plates", low >= -1e-9 and high <= (ceiling or 2) + 1e-9, f"z from {low} to {high}"
    sphere = 4 * math.pi * (3 / 4 / math.pi) ** (2 / 3)
    if ceiling:
        # The plates hold it, so above the sphere, but below the cube pressed flat on both
        # plates by two-sided constraints, which gives 5.5597.
        yield "area", sphere < area < 5.5597, f"{area}"
    else:
        yield "area near the sphere", abs(area - sphere) <= 0.02, f"{area}, sphere {sphere}"
        yield "lifted off", low > 0, f"lowest z {low}"
    return r


def closed_string(ax, ay, n=40):
    """A closed string of n vertices on the ellipse with semi-axes ax and ay."""
    pts = [(ax * math.cos(2 * math.pi * k / n), ay * math.sin(2 * math.pi * k / n)) for k in range(n)]
    return pts, ("string\nspace_dimension 2\nvertices\n"
                 + "".join(f"{k + 1} {x:.17g} {y:.17g}\n" for k, (x, y) in enumerate(pts))
                 + "edges\n" + "".join(f"{k + 1} {k + 1} {(k + 1) % n + 1}\n" for k in range(n)))


def surface_diffusion_velocity(pts):
    """The motion h_inverse_metric gives a closed string: minus the discrete Laplacian of the
    curvature along the unit normal, with curvature -force.normal/star and star half the two
    edges' lengths."""
    n = len(pts)
    def unit_normal(k):
        p, s = pts[k - 1], pts[(k + 1) % n]
        m = math.hypot(s[1] - p[1], s[0] - p[0])
        return (s[1] - p[1]) / m, (p[0] - s[0]) / m
    curv, star = [], []
    for k in range(n):
        p, q, s = pts[k - 1], pts[k], pts[(k + 1) % n]
        l1, l2 = math.dist(s, q), math.dist(p, q)
        force = [-((q[i] - s[i]) / l1 + (q[i] - p[i]) / l2) for i in range(2)]
        nn = unit_normal(k)
        star.append((l1 + l2) / 2)
        curv.append(-(force[0] * nn[0] + force[1] * nn[1]) / star[-1])
    out = []
    for k in range(n):
        lap = ((curv[(k + 1) % n] - curv[k]) / math.dist(pts[(k + 1) % n], pts[k])
               + (curv[k - 1] - curv[k]) / math.dist(pts[k - 1], pts[k])) / star[k]
        nn = unit_normal(k)
        out.append((lap * nn[0], lap * nn[1]))
    return out


def string_points(text, n):
    q = {int(i): (float(a), float(b)) for i, a, b in re.findall(r"@@P (\d+) (\S+) (\S+)", text)}
    return [q[k + 1] for k in range(n)] if len(q) == n else None


def polygon_area(pts):
    n = len(pts)
    return sum(pts[i][0] * pts[(i + 1) % n][1] - pts[(i + 1) % n][0] * pts[i][1] for i in range(n)) / 2


H_INVERSE_SHOW = 'printf "@@L %.17g\\n",total_length\nforeach vertex vv do printf "@@P %d %.17g %.17g\\n",id,x,y\n'


def h_inverse_metric_step_case(exe):
    """h_inverse_metric replaces the force by the Laplacian of the curvature, for motion by
    surface diffusion. One tiny step of a closed string must move each vertex by the documented
    discrete formula."""
    pts, text = closed_string(1.5, 0.7)
    dt = 1e-7
    r = written_model(exe, text, f"h_inverse_metric on\nm {dt}\ng 1\n" + H_INVERSE_SHOW)
    yield "survives", r.ended, r.why()
    after = string_points(r.out, len(pts))
    if after is None:
        yield "coordinates", False, "not printed"
        return r
    got = [((a[0] - p[0]) / dt, (a[1] - p[1]) / dt) for a, p in zip(after, pts)]
    want = surface_diffusion_velocity(pts)
    top = max(math.hypot(*w) for w in want)
    worst = max(math.hypot(g[0] - w[0], g[1] - w[1]) for g, w in zip(got, want))
    yield "velocities", worst <= 1e-6 * top, f"largest difference {worst / top:.3g} of the fastest"
    return r


def h_inverse_metric_flow_case(exe, ax, ay):
    """Surface diffusion of a closed string, in steps small enough to be stable (below about
    the edge length to the fourth over 16): the length must fall, the enclosed area stay, and
    an ellipse round out. A circle must not move."""
    pts, text = closed_string(ax, ay)
    script = "h_inverse_metric on\nm 2e-6\n" + (mark("S") + H_INVERSE_SHOW + "g 500\n") * 6 + mark("S") + H_INVERSE_SHOW
    r = written_model(exe, text, script, timeout=300)
    yield "survives", r.ended, r.why()
    lengths, areas, spreads = [], [], []
    for part in r.out.split("@@S\n")[1:]:
        p = string_points(part, len(pts))
        if p is None:
            continue
        lengths.append(float(re.search(r"@@L (\S+)", part).group(1)))
        areas.append(polygon_area(p))
        rad = [math.hypot(*v) for v in p]
        spreads.append(max(rad) - min(rad))
    yield "all printed", len(lengths) == 7, f"{len(lengths)} states"
    if len(lengths) < 2:
        return r
    a0 = polygon_area(pts)
    yield "area kept", max(abs(a - a0) for a in areas) <= 2e-4 * a0, f"{areas}"
    if ax == ay:
        yield "circle stays", max(spreads) < 1e-12 and max(lengths) - min(lengths) < 1e-12, \
            f"lengths {lengths[0]} to {lengths[-1]}, radius spread {max(spreads):.3g}"
    else:
        yield "length falls", all(b < a for a, b in zip(lengths, lengths[1:])), f"{lengths}"
        yield "rounds out", all(b < a for a, b in zip(spreads, spreads[1:])), f"{spreads}"
    return r


def h_inverse_metric_surface_case(exe):
    """Surface diffusion of the lumpy ball in the soapfilm model: in small steps the area
    must fall at every stage."""
    show = 'printf "@@A %.15g\\n",total_area\n'
    r = written_model(exe, quantity_methods.ball(""), "r\nh_inverse_metric on\nm 1e-5\n" + show + ("g 100\n" + show) * 4,
                      timeout=300)
    yield "survives", r.ended, r.why()
    err = re.search(r"ERROR:? \d+.*", r.out)
    yield "no error", not err, err.group(0) if err else ""
    areas = [float(v) for v in re.findall(r"@@A (\S+)", r.out)]
    yield "area falls", len(areas) == 5 and all(b < a for a, b in zip(areas, areas[1:])), f"{areas}"
    return r


COMMAND_MEMORY = 1 << 30  # printing a command used to loop until memory ran out


def printed_commands(exe, snippets, prefix, wrap):
    """Define each snippet as a procedure with wrap, print it, and return the run and, for
    each, what defining it said and what printing it gave."""
    script = commands.PREAMBLE + "".join(
        mark(f"D{i}") + wrap(i, s) + mark(f"P{i}") + f"print {prefix}{i}\n" for i, s in enumerate(snippets))
    r = evolver(exe, SAMPLES / "cube.fe", script + mark(f"D{len(snippets)}"), memory=COMMAND_MEMORY)
    clean = lambda s: s.replace("Enter command: ", "").replace("more> ", "")
    return r, [(clean(r.between(f"D{i}", f"P{i}")), clean(r.between(f"P{i}", f"D{i + 1}")).strip())
               for i in range(len(snippets))]


def command_print_case(exe, group):
    """Commands printed back from procedures, as in dump files, must read back as the same
    commands: some printed as other commands (showq as simplex_to_fe), with names that do not
    exist (body-metis, long_jiggle), without a space (zoom 1 1 as zoom 11), not at all (unset
    facet tension, help), or looped until memory ran out (zoom with arguments, whereami)."""
    snippets = commands.GROUPS[group]
    r1, first = printed_commands(exe, snippets, "tp", lambda i, s: f"tp{i} := {{ {s} }}\n")
    yield "survives", r1.ended, r1.why()
    r2, second = printed_commands(exe, [p for _, p in first], "tq", lambda i, p: f"tq{i} := {p}\n")
    yield "survives reading back", r2.ended, r2.why()
    for i, (s, (d1, p1), (d2, p2)) in enumerate(zip(snippets, first, second)):
        trouble = re.search(r"ERROR \d+.*|WARNING \d+.*|Internal error.*|\(unknown\)|syntax error", d1 + p1)
        if trouble:
            yield f"{i} prints", False, f"{s!r}: {trouble.group(0)}"
            continue
        trouble = re.search(r"ERROR \d+.*|WARNING \d+.*|syntax error", d2)
        yield (f"{i} reads back", not trouble and p1 == p2,
               f"{s!r} printed as {p1!r}, " + (trouble.group(0) if trouble else f"then as {p2!r}"))
    return r2


def command_run_case(exe, group):
    """Each command line of a group run once, in its own Evolver on cube.fe: it must not crash
    or hang, give no internal error, and leave Evolver taking commands. In the asan suite this
    also looks for memory errors in the command evaluator."""
    for i, s in enumerate(commands.GROUPS[group]):
        line = commands.RUN_INSTEAD.get(s, s)
        r = evolver(exe, SAMPLES / "cube.fe", commands.RUN_PREAMBLE + mark("RUN") + line + "\n"
                    + commands.RUN_REPLIES.get(s, "") + mark("AFTER") + 'printf "@@ST after %d\\n", 6*7\n',
                    prepend=commands.RUN_MODEL, timeout=30, memory=COMMAND_MEMORY)
        if s in commands.RUN_EXITS:
            yield f"{i} survives", r.rc is not None and r.rc >= 0, f"{s!r}: {r.why()}"
            continue
        yield f"{i} survives", r.ended, f"{s!r}: {r.why()}"
        bad = re.search(r"Internal error.*|Internal: .*", r.between("RUN"))
        yield f"{i} no internal error", not bad, f"{s!r}: {bad.group(0) if bad else ''}"
        yield f"{i} takes commands after", r.state("after") == [42.0], f"{s!r}"


def command_values_case(exe):
    """Lines whose output is known (commands.VALUES), each run once in its own Evolver on cube.fe:
    internal variables and element attributes set with each assignment operator, and arrays,
    including the refusals of what the array operations cannot do."""
    for i, (s, want) in enumerate(commands.VALUES):
        r = evolver(exe, SAMPLES / "cube.fe", commands.RUN_PREAMBLE + mark("RUN") + s + "\n"
                    + mark("AFTER") + 'printf "@@ST after %d\\n", 6*7\n',
                    prepend=commands.RUN_MODEL, timeout=30, memory=COMMAND_MEMORY)
        yield f"{i} survives", r.ended, f"{s!r}: {r.why()}"
        got = " ".join(r.between("RUN", "AFTER").replace("Enter command:", " ").split())
        ok = want in got if want.startswith("ERROR") else got == want
        yield f"{i} output", ok, f"{s!r}: got {got[:200]!r}, expected {want!r}"
        yield f"{i} takes commands after", r.state("after") == [42.0], f"{s!r}"


def constraint_global_case(exe):
    """set and unset constraint N global with N not a constraint: crashed in a surface without
    constraints, and in one with constraints marked an unused slot global, putting every vertex
    on it. Both must be refused, leaving the vertices as they were."""
    for label, model in (("no constraints", ""), ("constraint 5", commands.RUN_MODEL)):
        for command in ("set", "unset"):
            r = evolver(exe, SAMPLES / "cube.fe", mark("RUN") + f"{command} constraint 7 global\n"
                        + 'printf "@@ST on %d\\n", sum(vertex, sizeof(v_constraint_list))\n' * bool(model)
                        + 'printf "@@ST after %d\\n", 6*7\n', prepend=model, timeout=30)
            yield f"{label}/{command}/survives", r.ended, r.why()
            yield f"{label}/{command}/refused", "ERROR 1295" in r.out, "no ERROR 1295"
            yield f"{label}/{command}/takes commands after", r.state("after") == [42.0], ""
            if model:
                yield f"{label}/{command}/vertices kept", r.state("on") == [0.0], f"{r.state('on')}"
    return r


def _lexer_table(name):
    """Names and tokens of a keyword table in lexyy.c."""
    text = (ROOT / "src" / "lexyy.c").read_text(errors="replace")
    body = text[text.index(f"{name}[] = {{"):]
    return re.findall(r'\{\s*"([^"]+)"\s*,\s*([A-Z_0-9]+)', body[:body.index("};")])


def read_names_case(exe, table):
    """Every internal variable, or every toggle, read once in an expression by each of its names:
    each must give a number, without an error. Toggles also must read back as set."""
    names = [n for n, _ in _lexer_table(table)]
    tag = "V" if table == "internal_variables" else "T"
    script = "".join(f'printf "@@{tag} {n} %.17g\\n", {n}\n' for n in names)
    if tag == "T":
        script += "".join(f'{n} on\nprintf "@@ON {n} %d\\n", {n}\n{n} off\nprintf "@@OFF {n} %d\\n", {n}\n'
                          for n in READ_BACK_TOGGLES)
    r = evolver(exe, SAMPLES / "cube.fe", script, timeout=120)
    yield "survives", r.ended, r.why()
    got = set(re.findall(rf"@@{tag} (\S+) [-+0-9.eEnaif]+$", r.out, re.M))
    missing = [n for n in names if n not in got]
    yield "every name read", not missing, f"not read: {missing[:8]}"
    bad = re.search(r"Internal error.*|Internal: .*|ERROR \d+.*", r.out)
    yield "no error", not bad, bad.group(0) if bad else ""
    if tag == "T":
        on = dict(re.findall(r"@@ON (\S+) (\S+)", r.out))
        off = dict(re.findall(r"@@OFF (\S+) (\S+)", r.out))
        wrong = [n for n in READ_BACK_TOGGLES if on.get(n) != "1" or off.get(n) != "0"]
        yield "toggles read back", not wrong, f"wrong: {wrong}"
    return r


# Toggles that are safe to switch on and off in cube.fe, among them those that once read as 0
# with an internal error
READ_BACK_TOGGLES = ["star_finagling", "force_deletion", "circular_arc_draw", "rotate_lights",
                     "interp_normals", "squared_gradient", "jiggle", "hessian_normal", "conj_grad",
                     "autopop", "quiet", "check_increase", "verbose"]


DUMP_COMMANDS_MODEL = """parameter prm = 2
define vertex attribute vmark real
define fixarr real[3]
quantity qq info_only method edge_length global
"""

DUMP_COMMANDS = r"""read
function real fq(real ab, integer cc) { local dd; dd := ab^cc; return dd + 4*pi + 0.1 }
procedure pr2(real ab) { printf "@@pr2 %.17g\n", ab*fq(ab,2) }
work := { local aa; aa := 4*pi; fixarr[1] := aa/3;
  for ( inx := 1 ; inx < 3 ; inx += 1 ) { if inx == 2 then break; printf "@@loop %d\n",inx };
  foreach vertex vv where vv.x > 0.5 do vv.vmark := vv.x*2+1/3;
  printf "@@w %.17g %.17g %.17g\n", aa, sum(vertex,vmark), fixarr[1];
  xs := sprintf "%d-%s",3,"ab"; printf "@@s %s\n",xs; pr2(1.5);
  printf "@@q %.17g %.17g\n", qq.value, qq.modulus; set vertex vmark 0 where id == 1 }
never_run := { whereami; showq; close_show; zoom 1 0.5; help vertex; longj; body_metis 2;
  unset vertex bare where id == 1; set facet noncontent where id == 1;
  unset facet no_display where id == 1; print qq.volconst + qq.tolerance; prm := 4*pi + 1/3 }
"""


def dump_commands_case(exe):
    """Procedures and functions written into a dump must give the same results when the dump is
    loaded, and dumping that again must give the same file. Constants are written with as many
    digits as it takes to read back the same number: 4*pi was saved as 12.5663706143592."""
    cube = (SAMPLES / "cube.fe").read_text()
    text = DUMP_COMMANDS_MODEL + cube.partition("\nread")[0] + "\n" + DUMP_COMMANDS
    with tempfile.TemporaryDirectory(prefix="evdump_") as tmp:
        d1, d2 = Path(tmp) / "d1.dmp", Path(tmp) / "d2.dmp"
        r1 = written_model(exe, text, f'work\ndump "{d1}"\n', memory=COMMAND_MEMORY)
        yield "survives", r1.ended, r1.why()
        if not d1.exists():
            yield "dumped", False, r1.out[-300:]
            return r1
        r2 = evolver(exe, d1, f'work\ndump "{d2}"\n', memory=COMMAND_MEMORY)
        yield "survives reloading", r2.ended, r2.why()
        err = re.search(r"ERROR \d+.*|WARNING \d+.*|syntax error", r1.out + r2.out)
        yield "no error", not err, err.group(0) if err else ""
        # results only, not the echoed source lines with their formats
        results = [re.findall(r"^(?:Enter command: )?@@(\w+ [^%\n]*)$", r.out, re.M) for r in (r1, r2)]
        yield "results", len(results[0]) == 5 and results[0] == results[1], f"{results[0]} then {results[1]}"
        w = re.search(r"@@w (\d\S*)", r1.out)
        yield "4*pi", w is not None and float(w.group(1)) == 4 * math.pi, w.group(0) if w else ""
        lines = [p.read_text().splitlines() if p.exists() else [] for p in (d1, d2)]
        body = [[l for l in ls if not (l.endswith(": Dump of structure.") or l.startswith("// datafilename"))]
                for ls in lines]
        yield "dumped again the same", bool(body[0]) and body[0] == body[1], \
            next((f"{a!r} then {b!r}" for a, b in zip(*body) if a != b), f"{len(body[0])} and {len(body[1])} lines")
        dumped = "\n".join(lines[0])
        for want in ("aa := 12.566370614359172", "zoom 1 0.5", "help vertex", "longj", "body_metis 2",
                     "showq", "close_show", "whereami", "unset vertices bare", "set facets noncontent",
                     "unset facets no_display", "qq.volconst + qq.tolerance", "prm := 12.899703947692506"):
            yield f"writes {want}", want in dumped, ""
    return r2


# ------------------------------------------------- storage order, detorus, export files, help

ORDER_TYPES = ("vertex", "edge", "facet", "body", "facetedge")
ORDER_KEYS = "".join(f"define {t} attribute {t}_order_key real\n" for t in ORDER_TYPES)
REVERSE_ORDER = "".join(f"set {t} {t}_order_key -id\n" for t in ORDER_TYPES)
STORAGE_MODELS = {  # name: (sample, setup, space dimension)
    "cube": ("cube.fe", "r\nforeach edge ee where id == 3 do delete ee\n", 3),
    "torus": ("twointor.fe", "r\n", 3),
    "string": ("slidestr.fe", "r\n", 2),
    "quadratic": ("cube.fe", "quadratic\nr\n", 3),
    "lagrange": ("cube.fe", "lagrange 2\n", 3),
}


def element_state(label, dim, links=False):
    """Counts, energy, area, volumes, and every vertex's coordinates (in no particular order);
    with links, also how many edges and facets each vertex is found on."""
    coords = ", ".join(f"vv.x[{i}]" for i in range(1, dim + 1)) + (", sum(vv.edge, 1), sum(vv.facet, 1)" * links)
    fmt = " ".join(["%.12g"] * dim + ["%d %d"] * links)
    return (f'printf "@@ST {label} %d %d %d %d %.15g %.15g %.15g\\n", vertex_count, edge_count,'
            f" facet_count, body_count, total_energy, total_area, sum(body, volume)\n"
            + mark(f"X{label}") + f'foreach vertex vv do printf "@@P {fmt}\\n", {coords}\n'
            + mark(f"Y{label}"))


def vertex_points(r, label):
    return sorted(re.findall(r"@@P (.*)", r.between(f"X{label}", f"Y{label}")))


def checks_clean(r):
    """The output of the C command, between marks C and CEND, and whether it found nothing."""
    text = r.between("C", "CEND")
    return "Checks completed" in text and not re.search(r"ERROR|WARNING|rror", text), text.strip()[-200:]


def storage_order_case(exe, model, setup, dim):
    """reorder_storage sorts the elements by the *_order_key attributes, and renumber_all gives
    them ids in that order. The surface must stay the same, pass the checks, and evolve as before;
    only the ids change: with keys of -id, the vertex with the largest id becomes vertex 1."""
    evolve = "g 5\n" + element_state("evolved", dim) + "r\ng 2\n" + element_state("refined", dim)
    script = (ORDER_KEYS + setup + element_state("before", dim, links=True)
              + "foreach vertex vv where id == max(vertex, id) do "
              + 'printf "@@ST last %.12g %.12g\\n", vv.x, vv.y\n'
              + REVERSE_ORDER + "reorder_storage\nrenumber_all\n" + element_state("after", dim, links=True)
              + 'printf "@@ST first %.12g %.12g\\n", vertex[1].x, vertex[1].y\n'
              + 'printf "@@ST ids %d\\n", max(vertex, id)\n'
              + mark("C") + "C\n" + mark("CEND") + evolve)
    r = evolver(exe, SAMPLES / model, script, timeout=120)
    yield "survives", r.ended, r.why()
    err = re.search(r"(?:ERROR|WARNING) \d+.*", r.out)
    yield "no error", not err, err.group(0) if err else ""
    yield ("same surface", *close(r.state("after"), r.state("before"), 1e-12))
    before = vertex_points(r, "before")
    yield "same vertices", before != [] and vertex_points(r, "after") == before, f"{len(before)} vertices"
    first, last, after = r.state("first"), r.state("last"), r.state("after")
    yield "vertex 1 was the last", first is not None and first == last, f"{first}, last was {last}"
    yield "ids from 1", after is not None and r.state("ids") == after[:1], \
        f"largest id {r.state('ids')} of {after and after[0]} vertices"
    yield ("consistent", *checks_clean(r))
    p = evolver(exe, SAMPLES / model, ORDER_KEYS + setup + evolve, timeout=120)
    for stage in ("evolved", "refined"):
        yield (f"evolves the same: {stage}", *close(r.state(stage), p.state(stage), 1e-9))
    return r


def storage_order_unkeyed_case(exe):
    """Without the key attributes, reorder_storage is refused and the surface is left as it was."""
    script = ("r\n" + element_state("before", 3) + "reorder_storage\n" + element_state("after", 3)
              + mark("C") + "C\n" + mark("CEND") + "g 2\n" + element_state("evolved", 3))
    r = evolver(exe, SAMPLES / "cube.fe", script)
    yield "survives", r.ended, r.why()
    yield "refused", "ERROR 2188" in r.out, r.out[-300:]
    yield ("unchanged", *close(r.state("after"), r.state("before"), 0))
    yield "same vertices", vertex_points(r, "after") == vertex_points(r, "before"), ""
    yield ("consistent", *checks_clean(r))
    yield "evolves", r.state("evolved") is not None, ""
    return r


DETORUS = {  # name: (sample, display mode, space dimension)
    "film_raw": ("twointor.fe", "raw_cells", 3),
    "film_clipped": ("twointor.fe", "clipped", 3),
    "film_connected": ("twointor.fe", "connected", 3),
    "foam_clipped": ("phelanc.fe", "clipped", 3),
    "string_raw": ("100grain.fe", "raw_cells", 2),
    "string_clipped": ("100grain.fe", "clipped", 2),
}


def detorus_case(exe, model, mode, dim):
    """detorus makes the displayed copy of a torus surface into a real one and leaves the torus
    model. In raw and clipped mode the area (the length, for strings) stays the same, and clipped
    vertices lie in the unit cell. In connected mode each film body is drawn whole, so it keeps
    its volume, and its facets have the area of all its facets before."""
    body_line = 'printf "@@BODY %d %.12g %.12g\\n", bb.id, bb.volume, sum(bb.facet, area)'
    script = (f'foreach body bb do {body_line}\n' + mark("BODIES") + element_state("before", dim)
              + f"{mode}\ndetorus\n" + element_state("after", dim) + 'printf "@@ST torus %d\\n", torus\n'
              + mark("C") + "C\n" + mark("CEND") + f'foreach body bb do {body_line}\n' + mark("BEND"))
    r = evolver(exe, SAMPLES / model, script, timeout=180)
    yield "survives", r.ended, r.why()
    yield "torus model off", r.state("torus") == [0], f"torus = {r.state('torus')}"
    yield ("consistent", *checks_clean(r))
    before, after = r.state("before"), r.state("after")
    if before is None or after is None:
        yield "states", False, r.out[-300:]
        return r
    points = [list(map(float, p.split())) for p in vertex_points(r, "after")]
    if mode != "connected":
        yield ("same area", *close(after[5:6], before[5:6], 1e-12))
    if mode == "clipped":
        # phelanc's cell is 2 wide
        size = 2 if model == "phelanc.fe" else 1
        outside = [p for p in points if not all(-1e-9 <= c <= size + 1e-9 for c in p)]
        yield "inside the cell", points != [] and not outside, f"{len(outside)} outside, e.g. {outside[:2]}"
    if mode == "connected":
        old = {b[0]: b[1:] for b in re.findall(r"@@BODY (\d+) (\S+) (\S+)", r.out.partition("@@BODIES\n")[0])}
        new = re.findall(r"@@BODY (\d+) (\S+) (\S+)", r.between("CEND", "BEND"))
        kept = sorted((float(v), float(a)) for _, v, a in new)
        want = sorted((float(v), float(a)) for v, a in old.values())
        ok = len(kept) == len(want) and all(abs(x - y) < 1e-9 for p, q in zip(kept, want) for x, y in zip(p, q))
        yield "bodies kept whole", ok, f"{kept} after, {want} before"
    return r


# Content integrals of a wall that closes a body, the wall a level-set constraint or a
# parametric boundary: the manual gives both the same syntax and meaning.

def content_wall_model(model, wall):
    """A body closed by a straight wall: in the string model a blob on the line y = x/2, in the
    soapfilm model a tetrahedron on the plane z = x/2. The content integrand closes it; the true
    volume is that of the polygon or the tetrahedron. Boundary content counts with the opposite
    sign to constraint content (see CONTENT), so the two integrands differ in sign. Returns the
    datafile and the volume."""
    if model == "string":
        a, b, n = -0.6, 1.3, 8
        mid, half = ((a + b) / 2, (a + b) / 4), math.hypot(b - a, (b - a) / 2) / 2
        t = ((b - a) / (2 * half), (b - a) / (4 * half))
        normal = (-t[1], t[0])
        points = []
        for k in range(n + 1):
            angle = math.pi * k / n
            r = 0.8 * math.sin(angle) * (1 + 0.2 * math.sin(3 * angle))
            points.append(tuple(mid[i] + half * math.cos(angle) * t[i] + r * normal[i] for i in range(2)))
        true = 0.5 * sum(p[0] * q[1] - q[0] * p[1] for p, q in zip(points, points[1:] + points[:1]))
        if wall == "boundary":
            head = "boundary 1 parameters 1\nx1: p1\nx2: 0.5*p1\ncontent:\nc1: -x^2/4\n"
            on = [f"{p[0]:.15f} boundary 1" for p in points]
        else:
            head = "constraint 1\nformula: y = 0.5*x\ncontent:\nc1: x^2/4\n"
            on = [f"{p[0]:.15f} {p[1]:.15f} constraint 1" for p in points]
        vertices = [f"{k + 1} " + (on[k] if k in (0, n) else f"{p[0]:.15f} {p[1]:.15f}")
                    for k, p in enumerate(points)]
        edges = [f"{k} {k} {k + 1}" for k in range(1, n + 1)]
        faces = ["1 " + " ".join(str(k) for k in range(1, n + 1))]
        bodies = "1 1"
        head = "string\nspace_dimension 2\n" + head
    else:
        points = [(0, 0, 0), (1, 0, 0.5), (0, 1, 0), (0.3, 0.3, 1)]
        u, v, w = [[p[i] - points[0][i] for i in range(3)] for p in points[1:]]
        true = abs(u[0] * (v[1] * w[2] - v[2] * w[1]) - u[1] * (v[0] * w[2] - v[2] * w[0])
                   + u[2] * (v[0] * w[1] - v[1] * w[0])) / 6
        content = "content:\nc1: 0\nc2: {}x^2/4\nc3: 0\n".format
        if wall == "boundary":
            head = "boundary 1 parameters 2\nx1: p1\nx2: p2\nx3: 0.5*p1\n" + content("")
            on = " boundary 1"
            vertices = [f"{k + 1} {p[0]} {p[1]}{on}" for k, p in enumerate(points[:3])]
        else:
            head = "constraint 1\nformula: z = 0.5*x\n" + content("-")
            on = " constraint 1"
            vertices = [f"{k + 1} {p[0]} {p[1]} {p[2]}{on}" for k, p in enumerate(points[:3])]
        vertices.append("4 0.3 0.3 1")
        edges = [f"1 1 2{on}", f"2 2 3{on}", f"3 3 1{on}", "4 1 4", "5 2 4", "6 3 4"]
        faces = ["1 1 5 -4", "2 2 6 -5", "3 3 4 -6"]
        bodies = "1 1 2 3"
    return (head + "vertices\n" + "\n".join(vertices) + "\nedges\n" + "\n".join(edges) + "\nfaces\n"
            + "\n".join(faces) + f"\nbodies\n{bodies} volume {true:.15f}\n"), true


def content_wall_case(exe, model):
    """The same wall content as a constraint (the old way, and after convert_to_quantities) and
    as a boundary, which Evolver always does with named quantities. Each must give the true
    volume, before and after refining. With only the vertices on the wall free, one volume
    correction (g with scale 0) after raising the target by eps must leave an error of order
    eps^2, which needs the right volume gradient on the wall, with the content in it. And the
    pressures at the start must agree."""
    eps = 1e-4
    show = 'printf "@@ST {} %.15g\\n", {}\n'.format
    pressures = {}
    for wall, convert in (("constraint", False), ("constraint", True), ("boundary", False)):
        text, true = content_wall_model(model, wall)
        name = wall + (" with quantities" if convert else "")
        start = "convert_to_quantities\n" if convert else ""
        r = written_model(exe, text, start + show("v0", "body[1].volume") + "m 0\ng\n"
                          + show("pressure", "body[1].pressure") + "r\n" + show("v1", "body[1].volume"),
                          memory=1 << 30)
        yield f"{name}: survives", r.ended, r.why()
        err = re.search(r"ERROR:? \d+.*", r.out)
        yield f"{name}: no error", not err, err.group(0) if err else ""
        for label, what in (("v0", "true volume"), ("v1", "volume after r")):
            got = r.state(label)
            yield (f"{name}: {what}", got is not None and abs(got[0] - true) <= 1e-10 * true,
                   f"{got}, want {true:.15g}")
        pressures[name] = r.state("pressure")
        r = written_model(exe, text, start + f"fix vertex where not on_{wall} 1\n"
                          + f"body[1].target := body[1].target + {eps}\nm 0\ng\n"
                          + show("off", "body[1].volume - body[1].target"), memory=1 << 30)
        off = r.state("off")
        yield (f"{name}: one volume correction", off is not None and abs(off[0]) <= 10 * eps ** 2,
               f"volume off by {off} after raising the target by {eps}")
    got = list(pressures.values())
    yield ("same pressures", None not in got and all(abs(g[0] - got[0][0]) <= 1e-12 * abs(got[0][0])
                                                     for g in got), f"{pressures}")
    return r


# Dumping and reloading: every sample and fixture, and the cube in other models and with extra
# attributes of every type. The dump must load without errors and give the same surface, which
# must evolve the same way; and dumping that again must give the same file.

ATTRIBUTE_TYPES = ["real", "integer", "ulong_int", "uchar", "ushort_int", "uint", "long_int",
                   "char", "short_int"]
DUMP_ATTRIBUTES = (
    "".join(f"define vertex attribute a_{t} {t}\n" for t in ATTRIBUTE_TYPES)
    + "define vertex attribute a_arr real[2][3]\ndefine vertex attribute a_iarr integer[3]\n"
    # types with no value set, which a dump used to write in a form it could not read
    + "".join(f"define vertex attribute a_{t} {t}\n" for t in (
        "string", "vertex_type", "edge_type", "facet_type", "body_type", "facetedge_type",
        "element_id", "boundary_type", "constraint_type", "quantity_type", "method_instance_type",
        "procedure_type"))
    + "define edge attribute e_r real[2]\ndefine facet attribute f_i integer\n"
    + "define body attribute b_r real\n"
    + "".join(f"set vertex a_{t} id+{k}\n" for k, t in enumerate(ATTRIBUTE_TYPES))
    + "foreach vertex vv do { vv.a_arr[1][2] := vv.id/4; vv.a_arr[2][3] := -vv.id; "
      "vv.a_iarr[2] := 7*vv.id }\n"
    + "foreach edge ee do { ee.e_r[2] := ee.id*0.25 }\nset facet f_i 3*id\nset body b_r 0.125\n")
ATTRIBUTE_SUMS = "+".join([f"{k + 1}*sum(vertex,a_{t})" for k, t in enumerate(ATTRIBUTE_TYPES)]
                          + ["sum(vertex,a_arr[1][2]+a_arr[2][3])", "sum(vertex,a_iarr[2])",
                             "sum(edge,e_r[2])", "sum(facet,f_i)", "sum(body,b_r)"])
# name: (datafile, setup); the setup ends with one g, so that the Lagrange multipliers, which
# a dump keeps, are set before dumping
DUMPS = {
    **{f.stem: (f, "g\n") for f in sorted(SAMPLES.glob("*.fe"))},
    # the content fixtures need macros defined by their cases
    **{f"fixture_{f.stem}": (f, "g\n") for f in sorted(FIXTURES.glob("*.fe"))
       if not f.stem.startswith("content_")},
    "cube_refined": (SAMPLES / "cube.fe", "r\nr\ng\n"),
    "cube_quadratic": (SAMPLES / "cube.fe", "r\nquadratic\ng\n"),
    "cube_lagrange": (SAMPLES / "cube.fe", "lagrange 3\ng\n"),
    "cube_quantities": (SAMPLES / "cube.fe", "convert_to_quantities\nr\ng\n"),
    "cube_attributes": (SAMPLES / "cube.fe", DUMP_ATTRIBUTES + "g\n"),
    # a boundary attribute with values, written "boundary 1" since the boundary has no name
    "cat_attributes": (SAMPLES / "cat.fe", "define vertex attribute vb boundary_type\n"
                       "set vertex vb 1 where id < 3\ng\n"),
}
DUMP_SUMS = {"cube_attributes": ATTRIBUTE_SUMS, "cat_attributes": "sum(vertex,vb)"}


def unset_attribute_case(exe):
    """Attributes naming a boundary, constraint, quantity or method instance, never set, on a
    surface with none of these: printing or listing them read past the end of their lists."""
    kinds = ("boundary_type", "constraint_type", "quantity_type", "method_instance_type")
    script = "".join(f"define vertex attribute a_{k} {k}\n" for k in kinds)
    for k in kinds:
        script += mark(k) + f"print vertex[1].a_{k}\nlist vertex where id == 1\n" + mark(k + "_end")
    r = evolver(exe, SAMPLES / "cube.fe", script, memory=1 << 30)
    yield "survives", r.ended, r.why()
    for k in kinds:
        out = r.between(k, k + "_end")
        yield k, "none" in out and "ERROR" not in out, out


def dump_text(path):
    """A dump without its header, which names the files, and without comments, which hold
    values rounded for reading."""
    text = re.sub(r"/\*.*?\*/", "", path.read_text(errors="replace"), flags=re.S)
    return [line.rstrip() for line in text.splitlines()
            if "Dump of structure" not in line and "datafilename" not in line]


def _torus_code(a=0, b=0, c=0):
    return quantity_methods._torus_code(a, b, c)


# Elements of each built-in symmetry group whose actions, products and inverses are checked
SYMMETRY_ELEMENTS = {
    "rotate": list(range(-7, 8)), "rotate_power": list(range(-6, 7)),
    "flip_rotate": list(range(-7, 8)), "cubocta": list(range(64)),
    "xyz": list(range(-4, 5)) + list(range(8, 64, 7)),
    "cubelat": [pg + (_torus_code(*t) << 6) for pg in (0, 1, 6, 9, 21, 35, 46, 63)
                for t in ((0, 0, 0), (1, 0, 0), (0, -1, 2), (-2, 1, -1))],
    "central_symmetry": [0, 1], "screw_symmetry": list(range(-4, 5)),
    "quarter_turn": [_torus_code(a, b, c) for a in (-1, 0, 2) for b in (0, 1, -2)
                     for c in (-2, -1, 0, 1, 3)],
}


def symmetry_case(exe, group):
    """A built-in symmetry group: what its elements do to a point, against the manual's
    description, and that wrap_compose and wrap_inverse agree with doing elements one after the
    other. Then the sheet with each vertex in a frame of its own (see symmetric_sheet in
    methods.py) must have the plain sheet's energy, in the linear and quadratic models, and
    keep it, and pass check, when every vertex is moved to another frame by wrap_vertex."""
    declare, act, _, starts = quantity_methods.SYMMETRY[group]
    elements = SYMMETRY_ELEMENTS[group]
    x = (0.31, 0.52, 0.73)
    text = (declare + f'symmetry_group "{group.replace("_power", "")}"\nvertices\n'
            f"1 {x[0]} {x[1]} {x[2]}\n2 0.17 -0.29 0.44\nedges\n1 1 2\n")
    n = len(elements)
    put = f"vertex[1].x := {x[0]}; vertex[1].y := {x[1]}; vertex[1].z := {x[2]}"
    script = "\n".join([f"define ee integer[{n}]"] + [f"ee[{k + 1}] := {w}" for k, w in enumerate(elements)]) + f"""
for ( ia := 1 ; ia <= {n} ; ia += 1 ) {{ {put}; wrap_vertex(1, ee[ia]);
  printf "@@W %d %.17g %.17g %.17g\\n", ee[ia], vertex[1].x, vertex[1].y, vertex[1].z }}
dc := 0; di := 0;
for ( ia := 1 ; ia <= {n} ; ia += 1 ) {{ for ( ja := 1 ; ja <= {n} ; ja += 1 ) {{
  {put}; wrap_vertex(1, ee[ja]); wrap_vertex(1, ee[ia]);
  ax := vertex[1].x; ay := vertex[1].y; az := vertex[1].z;
  {put}; wrap_vertex(1, wrap_compose(ee[ia], ee[ja]));
  dd := abs(ax-vertex[1].x)+abs(ay-vertex[1].y)+abs(az-vertex[1].z);
  if dd > dc then {{ dc := dd; if dd > 1e-9 then printf "@@C %d %d\\n", ee[ia], ee[ja] }} }};
  {put}; wrap_vertex(1, ee[ia]); wrap_vertex(1, wrap_inverse(ee[ia]));
  dd := abs(vertex[1].x-{x[0]})+abs(vertex[1].y-{x[1]})+abs(vertex[1].z-{x[2]});
  if dd > di then {{ di := dd; if dd > 1e-9 then printf "@@I %d\\n", ee[ia] }} }}
printf "@@ST dev %.17g %.17g\\n", dc, di
"""
    r = written_model(exe, text, script)
    yield "survives the algebra", r.ended, r.why()
    got = {int(m.group(1)): [float(v) for v in m.group(2).split()]
           for m in re.finditer(r"@@W (\S+) (.*)", r.out)}
    wrong = [w for w in elements if w not in got or max(abs(a - b) for a, b in zip(got[w], act(w, x))) > 1e-12]
    yield "actions", len(got) == len(set(elements)) and not wrong, f"wrong for {wrong[:6]}"
    dev = r.state("dev") or [math.nan, math.nan]
    yield ("products", dev[0] <= 1e-12,
           f"off by {dev[0]:.3g} for {re.findall(r'@@C (.*)', r.out)[:4]}")
    yield ("inverses", dev[1] <= 1e-12, f"off by {dev[1]:.3g} for {re.findall(r'@@I (.*)', r.out)[:4]}")

    plain = quantity_methods.sheet("quantity len energy method edge_length global\n")
    moved = quantity_methods.symmetric_sheet(group)("quantity len energy method edge_length global\n")
    for model in ("linear", "quadratic"):
        to = "quadratic\n" if model == "quadratic" else ""
        show = 'recalc\nprintf "@@ST e %.17g %.17g\\n", total_energy, len.value\n'
        p = written_model(exe, plain, to + show)
        s = written_model(exe, moved, to + show + f"define hh integer[{len(starts)}]\n" + "".join(
                          f"hh[{k + 1}] := {w}\n" for k, w in enumerate(starts))
                          + f"foreach vertex vv do wrap_vertex(vv.id, "
                          f"hh[(vv.id*5) imod {len(starts)} + 1])\n" + show.replace(" e ", " f ")
                          + 'printf "@@CHECK\\n"\ncheck\n')
        yield f"{model}/survives", p.ended and s.ended, p.why() or s.why()
        want, start, after = p.state("e"), s.state("e"), s.state("f")
        ok = bool(want and start and after)
        yield (f"{model}/energy of the plain sheet",
               ok and all(abs(a - b) <= 1e-12 * max(1, abs(b)) for a, b in zip(start, want)),
               f"{start}, plain {want}")
        yield (f"{model}/energy kept by wrap_vertex",
               ok and all(abs(a - b) <= 1e-12 * max(1, abs(b)) for a, b in zip(after, want)),
               f"{after}, plain {want}")
        checked = s.out.partition("@@CHECK")[2]
        bad = re.search(r"(ERROR|error).*", checked)
        yield f"{model}/check", "@@CHECK" in s.out and not bad, bad.group(0) if bad else ""
    return r


def symmetry_limits_case(exe):
    """Uses of the symmetry groups at their edges: wrap_vertex on a vertex without edges, which
    looped for ever; a new rotation_order, which wrap_vertex ignored until the next recalc;
    flip_rotate of odd order, which crashed in loading; and quarter_turn without its period."""
    head = "vertices\n1 0.31 0.52 0.73\n2 0.17 -0.29 0.44\n3 0.5 0.6 0.7\nedges\n1 1 2\n"
    r = written_model(exe, 'symmetry_group "rotate"\n' + head,
                      'wrap_vertex(3, 1)\nprintf "@@ST lone %.17g %.17g %.17g\\n", vertex[3].x, '
                      'vertex[3].y, vertex[3].z\nrotation_order := 8\nwrap_vertex(1, 1)\n'
                      'printf "@@ST eighth %.17g %.17g %.17g\\n", vertex[1].x, vertex[1].y, vertex[1].z\n'
                      'printf "@@ST product %d\\n", wrap_compose(5, 4)\n', timeout=20)
    yield "survives", r.ended, r.why()
    def near(got, want):
        return bool(got) and len(got) == len(want) and all(abs(a - b) <= 1e-12 for a, b in zip(got, want))
    yield "vertex without edges", near(r.state("lone"), [0.6, -0.5, 0.7]), f"{r.state('lone')}"
    c = math.sqrt(0.5)
    yield ("new rotation_order", near(r.state("eighth"), [c * (0.31 + 0.52), c * (0.52 - 0.31), 0.73]),
           f"{r.state('eighth')}")
    yield "products in the new order", r.state("product") == [1.0], f"{r.state('product')}"
    r = written_model(exe, "parameter rotation_order = 5\nsymmetry_group \"flip_rotate\"\n"
                      + head.replace("1 1 2\n", "1 1 2 wrap 1\n"), "", timeout=20)
    yield "flip_rotate of odd order survives", r.ended, r.why()
    yield "flip_rotate of odd order refused", "ERROR 1618" in r.out, "no ERROR 1618"
    r = written_model(exe, 'symmetry_group "quarter_turn"\n' + head.replace("1 1 2\n", "1 1 2 wrap 4096\n"),
                      "", timeout=20)
    yield "quarter_turn without its period survives", r.ended, r.why()
    yield "quarter_turn without its period refused", "ERROR 4008" in r.out, "no ERROR 4008"
    return r


def _det(rows):
    """Determinant by expansion along the first row, for the small matrices of orientation tests."""
    if len(rows) == 1:
        return rows[0][0]
    return sum((-1) ** j * rows[0][j] * _det([r[:j] + r[j + 1:] for r in rows[1:]]) for j in range(len(rows)))


def _simplex_tetrahedra(apexes, groups):
    """Tetrahedra in the simplex model on the triangle (0,0,0), (1,0,0), (0,1,0) and two apexes
    above and below it, each listed with positive orientation."""
    P = {1: (0, 0, 0), 2: (1, 0, 0), 3: (0, 1, 0), 4: (0.3, 0.3, apexes), 5: (0.3, 0.3, -apexes)}
    cells = []
    for t in groups:
        if _det([[P[v][i] - P[t[0]][i] for i in range(3)] for v in t[1:]]) < 0:
            t = (t[1], t[0]) + t[2:]
        cells.append(t)
    return ("simplex_representation\nsurface_dimension 3\nvertices\n"
            + "".join(f"{k} {x} {y} {z}\n" for k, (x, y, z) in P.items())
            + "faces\n" + "".join(f"{i} " + " ".join(map(str, t)) + "\n" for i, t in enumerate(cells, 1)))


SIMPLEX_SQUARE = "simplex_representation\nvertices\n1 0 0 0\n2 1 0 0\n3 1 1 0\n4 0 1 0\nfaces\n1 1 2 3\n2 1 3 4\n"
# Two triangles on the long diagonal of a flat kite, which equiangulation swaps for the short one
SIMPLEX_KITE = "simplex_representation\nvertices\n1 0 0 0\n2 2 0 0\n3 1 0.2 0\n4 1 -0.2 0\nfaces\n1 1 2 3\n2 1 4 2\n"

# name: (datafile, command, facets and vertices after it, or None to compare with r)
SIMPLEX_MODIFY = {
    "square_long_one": (SIMPLEX_SQUARE, "l 1.2", (4, 5)),
    "square_long_all": (SIMPLEX_SQUARE, "l 0.9", None),
    "ball_long": (quantity_methods.simplex_ball(""), "l 0.5", None),
    "kite_equiangulate": (SIMPLEX_KITE, "u", (2, 4)),
    "tetrahedra_2_to_3": (_simplex_tetrahedra(0.5, ((1, 2, 3, 4), (1, 3, 2, 5))), "u", (3, 5)),
    "tetrahedra_3_to_2": (_simplex_tetrahedra(2, ((1, 2, 4, 5), (2, 3, 4, 5), (3, 1, 4, 5))), "u", (2, 5)),
    # the vertex at (0.75,0.5) is moved next to the one at the centre
    "square_tiny_edge": (SIMPLEX_SQUARE, "r\nr\nset vertex x 0.52 where abs(x-0.75) < 1e-6 and abs(y-0.5) < 1e-6\n"
                         "t 0.05", (30, 24)),
    "curve_refine": (quantity_methods.simplex_curve(""), "r\nl 0.05", (32, 33)),
    # each tetrahedron into 8; the 5 vertices and 9 edges give 14 vertices
    "tetrahedra_refine": (_simplex_tetrahedra(0.5, ((1, 2, 3, 4), (1, 3, 2, 5))), "r", (16, 14)),
    # dimension 4, where the division of the simplex's inside is worked out, not tabled
    "simplex4_refine": ("simplex_representation\nspace_dimension 4\nsurface_dimension 4\nvertices\n"
                        "1 0 0 0 0\n2 1 0 0 0\n3 0 1 0 0\n4 0 0 1 0\n5 0.2 0.1 0.3 1\nfaces\n1 1 2 3 4 5\n", "r",
                        (16, 15)),
}


def _simplex_orientations(out):
    """Whether each facet listed in the output is positively oriented: a simplex of the space's
    dimension by its determinant, a triangle in the plane z = 0 counterclockwise, a triangle in
    space outward from the origin. Edges in a simplex curve have no orientation to check."""
    V = {int(a): tuple(map(float, b)) for a, *b in (l.split() for l in re.findall(r"@@V (\d.*)", out))}
    signs = []
    for f in (list(map(int, l.split()))[1:] for l in re.findall(r"@@F (\d.*)", out)):
        n = len(V[f[0]])
        d = [[V[v][i] - V[f[0]][i] for i in range(n)] for v in f[1:]]
        if len(f) == n + 1:
            signs.append(_det(d) > 0)
        elif len(f) == 3 and all(abs(V[v][2]) < 1e-12 for v in f):
            signs.append(_det([row[:2] for row in d]) > 0)
        elif len(f) == 3:
            (a, b, c), (u, w) = (V[v] for v in f), d
            n = (u[1] * w[2] - u[2] * w[1], u[2] * w[0] - u[0] * w[2], u[0] * w[1] - u[1] * w[0])
            signs.append(sum(n[i] * (a[i] + b[i] + c[i]) for i in range(3)) > 0)
    return signs


def simplex_modify_case(exe, name):
    """Dividing long edges (l), equiangulating (u), deleting tiny edges (t) and refining (r) in the
    simplex model. Each must keep the area, or the volume of tetrahedra, give the expected numbers
    of facets and vertices (l dividing every edge as r does), keep every facet positively oriented,
    and leave a surface that passes check. l once divided shared edges twice, leaving overlapping
    facets, and u reversed one of the two new triangles."""
    model, command, counts = SIMPLEX_MODIFY[name]
    show = 'printf "@@ST {} %.15g %d %d\\n", total_area, facet_count, vertex_count\n'
    listing = ('foreach vertex vv do { printf "@@V %d", vv.id; '
               'for ( kk := 1 ; kk <= space_dimension ; kk += 1 ) printf " %.17g", vv.__x[kk]; printf "\\n" }\n'
               'foreach facet ff do { printf "@@F %d", ff.id; foreach ff.vertex vv do printf " %d", vv.id; '
               'printf "\\n" }\n')
    r = written_model(exe, model, show.format("before") + command + "\n" + show.format("after") + listing
                      + "check\n" + show.format("checked"), timeout=60, memory=1 << 30)
    yield "survives", r.ended, r.why()
    before, after = r.state("before"), r.state("after")
    yield "loads", before is not None, (re.findall(r"ERROR.*", r.out) or [""])[0]
    if before is None or after is None:
        return r
    yield "area kept", abs(after[0] - before[0]) <= 1e-12 * before[0], f"{before[0]} -> {after[0]}"
    if counts is None:
        ref = written_model(exe, model, "r\n" + show.format("after"), timeout=60, memory=1 << 30)
        counts = tuple(ref.state("after")[1:]) if ref.state("after") else None
    yield "facets and vertices", tuple(after[1:]) == tuple(map(float, counts)), f"{after[1:]}, expected {counts}"
    signs = _simplex_orientations(r.out)
    yield "oriented", all(signs), f"{signs.count(False)} of {len(signs)} facets reversed"
    bad = re.search(r"ERROR.*|[Ii]nternal.*|.*[1-9]\d* errors.*", r.out)
    yield "passes check", not bad and r.state("checked") is not None, bad.group(0) if bad else ""
    return r


def simplex_facet_normal_case(exe):
    """Asking for a facet normal in the simplex model is refused, with a message that is not
    reported as an internal error."""
    r = written_model(exe, SIMPLEX_SQUARE, "print facet[1].facet_normal\n" + 'printf "@@ST after %d\\n", 6*7\n',
                      timeout=20)
    yield "survives", r.ended, r.why()
    message = re.search(r"ERROR 1368.*", r.out)
    yield "refused", bool(message), "no ERROR 1368"
    yield "not internal", message and "nternal" not in message.group(0), message.group(0) if message else ""
    yield "takes commands after", r.state("after") == [42.0], ""
    return r


def content_rank_case(exe, ranks):
    """A string corner between two walls with content integrals, its vertex on both. With
    content_rank 1 and 2 each wall's content must go to the cell beside it, giving the cells'
    true areas; with the ranks reversed the old content code and convert_to_quantities must at
    least agree. convert_to_quantities has its own copy of the rank ordering."""
    C, Q1, P, Q2 = (1, 0), (2.4, 0.7), (2, 1), (1.6, 1.2)
    def area(*p): return 0.5 * sum(a[0] * b[1] - b[0] * a[1] for a, b in zip(p, p[1:] + p[:1]))
    model = (f"string\nspace_dimension 2\n"
             f"constraint 5 content_rank {ranks[0]}\nformula: y = 0.5*x - 0.5\ncontent:\nc1: x^2/4 - 0.5*x\n"
             f"constraint 7 content_rank {ranks[1]}\nformula: y = 2*x - 2\ncontent:\nc1: x^2 - 2*x\n"
             f"vertices\n1 {C[0]} {C[1]} constraints 5 7\n2 {Q1[0]} {Q1[1]} constraint 5\n3 {P[0]} {P[1]}\n"
             f"4 {Q2[0]} {Q2[1]} constraint 7\nedges\n1 2 3\n2 1 3\n3 3 4\nfaces\n1 1 -2\n2 2 3\n"
             "bodies\n1 1\n2 2\n")
    show = 'printf "@@ST {} %.15g %.15g\\n", body[1].volume, body[2].volume\n'
    r = written_model(exe, model, show.format("old") + "convert_to_quantities\nrecalc\n"
                      + show.format("quantities"), timeout=30)
    yield "survives", r.ended, r.why()
    old, new = r.state("old"), r.state("quantities")
    if ranks == (1, 2):
        true = (area(C, Q1, P), area(C, P, Q2))
        yield "true volumes", old is not None and all(abs(g - t) < 1e-12 for g, t in zip(old, true)), \
            f"{old}, expected {true}"
    yield "same after convert_to_quantities", old is not None and new is not None \
        and all(abs(a - b) < 1e-12 for a, b in zip(old, new)), f"{old} -> {new}"
    return r


def lagrange_average_case(exe, order):
    """Vertex averaging (V) in the Lagrange model on a flat square of four triangles, its
    corners and centre fixed: after edge nodes are slid along their edges and facet nodes moved
    within the plane, V must put every node back in its regular place, keeping the area 1 and
    the square flat."""
    square = ("vertices\n1 0 0 0 fixed\n2 1 0 0 fixed\n3 1 1 0 fixed\n4 0 1 0 fixed\n5 0.5 0.5 0 fixed\n"
              "edges\n1 1 2\n2 2 3\n3 3 4\n4 4 1\n5 1 5\n6 2 5\n7 3 5\n8 4 5\n"
              "faces\n1 1 6 -5\n2 2 7 -6\n3 3 8 -7\n4 4 5 -8\n")
    off = "max(vertex, sqrt((x-x0[1])^2 + (y-x0[2])^2))"
    script = (f"define vertex attribute x0 real[2]\nlagrange {order}\n"
              "foreach vertex vv do { vv.x0[1] := vv.x; vv.x0[2] := vv.y }\n"
              "foreach edge ee do foreach ee.vertex vv where not fixed do "
              "{ vv.x += 0.06*sin(7*vv.id)*(ee.vertex[2].x-ee.vertex[1].x); "
              "vv.y += 0.06*sin(7*vv.id)*(ee.vertex[2].y-ee.vertex[1].y) }\n"
              "foreach facet ff do foreach ff.vertex vv where not fixed and valence == 0 do "
              "{ vv.x += 0.03*sin(3*vv.id); vv.y += 0.03*cos(5*vv.id) }\n"
              f'printf "@@ST moved %.15g %.15g\\n", total_area, {off}\n'
              "V 60\n"
              f'printf "@@ST averaged %.15g %.15g %.15g\\n", total_area, {off}, max(vertex, abs(z))\n')
    r = written_model(exe, square, script, timeout=60)
    yield "survives", r.ended, r.why()
    moved, done = r.state("moved"), r.state("averaged")
    yield "nodes moved", moved is not None and moved[1] > 0.01, f"{moved}"
    yield "nodes back", done is not None and done[1] < 1e-9, f"{done}"
    yield "area and flatness kept", done is not None and abs(done[0] - 1) < 1e-12 and done[2] == 0, f"{done}"
    bad = re.search(r"ERROR.*|[Ii]nternal.*", r.out)
    yield "no error", not bad, bad.group(0) if bad else ""
    return r


def _inverse3(G):
    """Inverse of a 3x3 matrix."""
    d = _det(G)
    return [[(G[(j + 1) % 3][(i + 1) % 3] * G[(j + 2) % 3][(i + 2) % 3]
              - G[(j + 1) % 3][(i + 2) % 3] * G[(j + 2) % 3][(i + 1) % 3]) / d for j in range(3)] for i in range(3)]


def _times(M, v): return [sum(M[i][j] * v[j] for j in range(3)) for i in range(3)]


def _dot(a, b): return sum(p * q for p, q in zip(a, b))


def _klein(x, f):
    r, xf = _dot(x, x), _dot(x, f)
    return [(f[i] - x[i] * xf) * (1 - r) for i in range(3)]


def _zener(f, z=0.05):
    m = math.sqrt(_dot(f, f))
    return [(m - z) * c / m if m > z else 0.0 for c in f]


def _normal_motion(f, n):
    n = [c / math.sqrt(_dot(n, n)) for c in n]
    return [_dot(f, n) * c for c in n]


def _shrunk_sheet(head):
    """The curved sheet moved into the unit disk, for the Klein metric."""
    text = quantity_methods.sheet(head)
    start, _, rest = text.partition("vertices\n")
    rows, _, tail = rest.partition("edges\n")
    moved = []
    for row in rows.splitlines():
        k, x, y, *more = row.split()
        moved.append(" ".join([k, f"{0.6 * float(x) - 0.3:.6g}", f"{0.6 * float(y) - 0.3:.6g}", *more]))
    return start + "vertices\n" + "\n".join(moved) + "\nedges\n" + tail


_CONVERT = "metric_convert on\n"
# name: (datafile, commands before the step, velocity from position, force and vertex normal).
# metric_convert is off by default, leaving the velocity the force.
MOTIONS = {
    "plain": (quantity_methods.sheet(""), "", lambda x, f, n, s: f),
    "conformal": (quantity_methods.sheet("conformal_metric 1 + x^2 + 2*y^2\n"), _CONVERT,
                  lambda x, f, n, s: [c / (1 + x[0] ** 2 + 2 * x[1] ** 2) for c in f]),
    "conformal_unconverted": (quantity_methods.sheet("conformal_metric 1 + x^2 + 2*y^2\n"),
                              _CONVERT + "metric_convert off\n", lambda x, f, n, s: f),
    "conformal_conversion": (quantity_methods.sheet("conformal_metric 1 + x^2 + 2*y^2\n"), "metric_conversion on\n",
                             lambda x, f, n, s: [c / (1 + x[0] ** 2 + 2 * x[1] ** 2) for c in f]),
    "klein": (_shrunk_sheet("klein_metric\n"), _CONVERT, lambda x, f, n, s: _klein(x, f)),
    "metric": (quantity_methods.sheet("metric\n2+x^2 0.5 0\n0.5 3 y\n0 y 2\n"), _CONVERT,
               lambda x, f, n, s: _times(_inverse3([[2 + x[0] ** 2, 0.5, 0], [0.5, 3, x[1]], [0, x[1], 2]]), f)),
    "mobility": (quantity_methods.sheet("mobility 2 + x*y\n"), "", lambda x, f, n, s: [c * (2 + x[0] * x[1]) for c in f]),
    "mobility_tensor": (quantity_methods.sheet("mobility_tensor\n1 x 0\nx 2 0\n0 0 3\n"), "",
                        lambda x, f, n, s: _times([[1, x[0], 0], [x[0], 2, 0], [0, 0, 3]], f)),
    "metric_and_mobility": (quantity_methods.sheet("conformal_metric 1 + x^2\nmobility 2 + y\n"), _CONVERT,
                            lambda x, f, n, s: [c * (2 + x[1]) / (1 + x[0] ** 2) for c in f]),
    "zener_drag": (quantity_methods.sheet("parameter zener_coeff = 0.05\n"), "zener_drag on\n",
                   lambda x, f, n, s: _zener(f)),
    "normal_motion": (quantity_methods.sheet(""), "normal_motion on\n", lambda x, f, n, s: _normal_motion(f, n)),
    # the velocity is the force over a third of the star area, or half the star length
    "area_normalization": (quantity_methods.sheet(""), "area_normalization\n", lambda x, f, n, s: [c * 3 / s for c in f]),
    "area_normalization_string": (quantity_methods.curve(""), "area_normalization\n",
                                  lambda x, f, n, s: [c * 2 / s for c in f]),
}


def motion_case(exe, name):
    """One gradient step at a fixed scale on the curved sheet or a curve: the velocity of each
    free vertex must be its force converted by the metric, mobility, Zener drag, normal motion or
    area normalization, as the manual gives them, at the vertex's place before the step; fixed
    vertices must not move. With metric_convert on, g once never ended."""
    model, setup, expected = MOTIONS[name]
    before = ('foreach vertex vv do printf "@@B %d %.17g %.17g %.17g %.17g %.17g %.17g %d\\n", vv.id, '
              'vv.x, vv.y, vv.z, vv.vertexnormal[1], vv.vertexnormal[2], vv.vertexnormal[3], vv.fixed\n')
    cells = "edge ee do { printf \"@@T\"; foreach ee" if "string" in model else "facet ee do { printf \"@@T\"; foreach ee"
    before += f'foreach {cells}.vertex vv do printf " %d", vv.id; printf "\\n" }}\n'
    after = ('foreach vertex vv do printf "@@A %d %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\\n", '
             'vv.id, vv.v_force[1], vv.v_force[2], vv.v_force[3], vv.v_velocity[1], vv.v_velocity[2], '
             'vv.v_velocity[3], vv.x, vv.y, vv.z\n')
    r = written_model(exe, model, setup + "recalc\n" + before + "m 0.001\ng 1\n" + after,
                      timeout=30)
    yield "survives", r.ended, r.why()
    bad = re.search(r"ERROR.*|WARNING.*|[Ii]nternal.*", r.out)
    yield "no error", not bad, bad.group(0) if bad else ""
    B = {int(a): list(map(float, b)) for a, *b in (l.split() for l in re.findall(r"@@B (\d.*)", r.out))}
    A = {int(a): list(map(float, b)) for a, *b in (l.split() for l in re.findall(r"@@A (\d.*)", r.out))}
    yield "every vertex listed", B and B.keys() == A.keys(), f"{len(B)} before, {len(A)} after"
    if not B or B.keys() != A.keys():
        return r
    star = dict.fromkeys(B, 0.0)
    for cell in (list(map(int, l.split())) for l in re.findall(r"@@T (\d.*)", r.out)):
        p = [B[v][:3] for v in cell]
        if len(p) == 2:
            size = math.dist(*p)
        else:
            u, w = [p[1][i] - p[0][i] for i in range(3)], [p[2][i] - p[0][i] for i in range(3)]
            size = math.sqrt(sum((u[(i + 1) % 3] * w[(i + 2) % 3] - u[(i + 2) % 3] * w[(i + 1) % 3]) ** 2
                                 for i in range(3))) / 2
        for v in cell:
            star[v] += size
    worst, moved = 0.0, 0.0
    for v, (x, y, z, *n, fixed) in B.items():
        f, vel, new = A[v][:3], A[v][3:6], A[v][6:]
        want = [0.0] * 3 if fixed else expected([x, y, z], f, n, star[v])
        worst = max(worst, max(abs(p - q) for p, q in zip(vel, want)) / (1e-300 + max(map(abs, f))))
        moved = max(moved, max(abs(new[i] - [x, y, z][i] - 0.001 * vel[i]) for i in range(3)))
    yield "velocities", worst < 1e-12, f"worst relative difference {worst:.3g}"
    yield "moved by scale times velocity", moved < 1e-15, f"{moved:.3g}"
    return r


def _lumpy_loop(head, n=12):
    """A lumpy closed curve in the plane bounding a body."""
    rows = []
    for k in range(n):
        t = 2 * math.pi * k / n
        r = 1 + 0.2 * math.sin(3 * t) + 0.1 * math.cos(2 * t)
        rows.append(f"{k + 1} {r * math.cos(t):.6g} {r * math.sin(t):.6g}")
    return ("string\nspace_dimension 2\n" + head + "vertices\n" + "\n".join(rows) + "\nedges\n"
            + "\n".join(f"{k} {k} {k % n + 1}" for k in range(1, n + 1))
            + "\nfaces\n1 " + " ".join(map(str, range(1, n + 1))) + "\nbodies\n1 1\n")


def laplacian_mean_curvature_case(exe, model):
    """laplacian_mean_curvature on a lumpy closed curve and a lumpy ball. Its value must be the
    Dirichlet integral of the mean curvature it stores in lmc_mean_curvature, linear on each
    edge or facet, as the code's comment says. Its force, the difference between a run with it
    as energy and one with it info_only, must be along each vertex's volume gradient, and must
    leave the volume unchanged, since it is the divergence of a flux."""
    make = _lumpy_loop if model == "string" else \
        (lambda head: quantity_methods.ball(head) + "bodies\n1 " + " ".join(map(str, range(1, 21))) + "\n")
    z, fz = ("0", "0") if model == "string" else ("vv.z", "vv.v_force[3]")
    cells = "edge" if model == "string" else "facet"
    script = ('recalc\nprintf "@@Q %.17g\\n", lmc.value\n'
              f'foreach vertex vv do printf "@@B %d %.17g %.17g %.17g %.17g\\n", vv.id, vv.x, vv.y, {z}, '
              'vv.lmc_mean_curvature\n'
              f'foreach {cells} ee do {{ printf "@@T"; foreach ee.vertex vv do printf " %d", vv.id; printf "\\n" }}\n'
              'm 0.0001\ng 1\n'
              f'foreach vertex vv do printf "@@A %d %.17g %.17g %.17g\\n", vv.id, vv.v_force[1], vv.v_force[2], {fz}\n')
    runs = {kind: written_model(exe, make(f"quantity lmc {kind} method laplacian_mean_curvature global\n"),
                                script, timeout=30) for kind in ("energy", "info_only")}
    for kind, r in runs.items():
        yield f"{kind}/survives", r.ended, r.why()
        bad = re.search(r"ERROR.*|WARNING.*|[Ii]nternal.*", r.out)
        yield f"{kind}/no error", not bad, bad.group(0) if bad else ""
    r = runs["energy"]
    rows = lambda tag, out: {int(a): list(map(float, b)) for a, *b in (l.split() for l in re.findall(rf"@@{tag} (\d.*)", out))}
    B, F1, F2 = rows("B", r.out), rows("A", r.out), rows("A", runs["info_only"].out)
    value = re.search(r"@@Q (\S+)", r.out)
    yield "listed", bool(B and value and F1.keys() == F2.keys() == B.keys()), ""
    if not (B and value and F1.keys() == F2.keys() == B.keys()):
        return r
    P, H = {v: b[:3] for v, b in B.items()}, {v: b[3] for v, b in B.items()}
    dirichlet, vgrad = 0.0, {v: [0.0] * 3 for v in B}
    for c in (list(map(int, l.split())) for l in re.findall(r"@@T (\d.*)", r.out)):
        if len(c) == 2:
            a, b = c
            dirichlet += (H[a] - H[b]) ** 2 / math.dist(P[a], P[b])
            # the area is the sum over edges of (x_a y_b - x_b y_a)/2
            vgrad[a][0] += P[b][1] / 2; vgrad[a][1] -= P[b][0] / 2
            vgrad[b][0] -= P[a][1] / 2; vgrad[b][1] += P[a][0] / 2
        else:
            s1, s2 = ([P[w][i] - P[c[0]][i] for i in range(3)] for w in c[1:])
            s11, s12, s22 = _dot(s1, s1), _dot(s1, s2), _dot(s2, s2)
            d1, d2 = H[c[1]] - H[c[0]], H[c[2]] - H[c[0]]
            dirichlet += (d1 * d1 * s22 - 2 * d1 * d2 * s12 + d2 * d2 * s11) / (2 * math.sqrt(s11 * s22 - s12 * s12))
            # the volume is the sum over facets of the triple product over 6
            for a, b, d in ((c[0], c[1], c[2]), (c[1], c[2], c[0]), (c[2], c[0], c[1])):
                for i in range(3):
                    vgrad[a][i] += (P[b][(i + 1) % 3] * P[d][(i + 2) % 3] - P[b][(i + 2) % 3] * P[d][(i + 1) % 3]) / 6
    value = float(value.group(1))
    yield "value", abs(value - dirichlet) <= 1e-12 * abs(dirichlet), f"{value}, Dirichlet integral {dirichlet}"
    force = {v: [F1[v][i] - F2[v][i] for i in range(3)] for v in B}
    size = max(math.sqrt(_dot(force[v], force[v]) * _dot(vgrad[v], vgrad[v])) for v in B)
    across = max(math.sqrt(sum((force[v][(i + 1) % 3] * vgrad[v][(i + 2) % 3]
                                - force[v][(i + 2) % 3] * vgrad[v][(i + 1) % 3]) ** 2 for i in range(3))) for v in B)
    yield "moves along the volume gradient", size > 0 and across <= 1e-12 * size, f"{across:.3g} across of {size:.3g}"
    rate = sum(_dot(force[v], vgrad[v]) for v in B)
    yield "keeps the volume", abs(rate) <= 1e-12 * len(B) * size, f"volume rate {rate:.3g}"
    return r


_TRIANGLES = "vertices\n1 0 0 0\n2 1 0 0\n3 0 1 0\n4 0 0 1\nedges\n1 1 2\n2 2 3\n3 3 1\n4 1 4\n5 2 4\n6 3 4\n"
_TETRAHEDRON = _TRIANGLES + "faces\n1 1 2 3\n2 -1 4 -5\n3 -2 5 -6\n4 -3 6 -4\nbodies\n1 -1 -2 -3 -4\n"
# name: (datafile, commands before check, the report expected, or None for none)
CHECK_REPORTS = {
    "consistent": (_TETRAHEDRON, "", None),
    "body_facet_flipped": (_TETRAHEDRON.replace("1 -1 -2 -3 -4", "1 -1 2 -3 -4"), "", "WARNING 8745"),
    "backbody_unset": (_TETRAHEDRON, "unset facet[2] backbody\n", "WARNING 8745"),
    "frontbody_set": (_TETRAHEDRON, "set facet[2] frontbody 1\n", "WARNING 8745"),
    "facets_same_vertices": (_TRIANGLES + "faces\n1 1 2 3\n2 1 2 3\n", "", "WARNING 8473"),
    "edges_same_ends": (_TRIANGLES + "7 1 2\nfaces\n1 1 2 3\n2 7 2 3\n", "", "WARNING 8744"),
    "edge_loop": (_TRIANGLES + "7 1 1\nfaces\n1 1 2 3\n", "", "Edge 7 is loop on vertex 1"),
    "string_edge_loop": ("string\nvertices\n1 0 0 0\n2 1 0 0\nedges\n1 1 1\n2 1 2\n", "", "Edge 1 is loop on vertex 1"),
}


def check_original_names_case(exe):
    """check names an element by its number in the datafile too, when loading renumbered it:
    an isolated vertex 20 that became vertex 9, and an edge 40 with no facet that became edge
    13. The message gave the new number twice."""
    text = datafiles.CUBE.replace("8  0.0 1.0 1.0", "8  0.0 1.0 1.0\n20  2 2 2\n21  3 3 3\n22  4 4 4", 1)
    text = text.replace("faces", "40 21 22\nfaces", 1)
    r = written_model(exe, text, "check\n", timeout=30)
    yield "survives", r.ended, r.why()
    for what, new, old in (("vertex", 9, 20), ("edge", 13, 40)):
        report = re.search(rf"{what.capitalize()} {new} has no (?:edges|facets)[^\n]*\n\s*\(originally {what} (\d+)\)",
                           r.out)
        yield (f"{what} {old}", report is not None and report.group(1) == str(old),
               report.group(0) if report else f"no report of {what} {new}")


def check_reports_case(exe, name):
    """check on a surface made inconsistent in the datafile or by commands must report the
    fault, and must report nothing for a consistent one; either way it must go on taking
    commands."""
    model, setup, report = CHECK_REPORTS[name]
    r = written_model(exe, model, setup + mark("CHECK") + "check\n" + 'printf "@@ST after %d\\n", 6*7\n', timeout=20)
    yield "survives", r.ended, r.why()
    out = r.between("CHECK", "END")
    found = re.search(r"WARNING \d+.*|ERROR \d+.*|.* is loop on .*", out)
    if report is None:
        yield "reports nothing", not found, found.group(0) if found else ""
    else:
        yield "reported", report in out, found.group(0) if found else "nothing reported"
    yield "takes commands after", r.state("after") == [42.0], ""
    return r


def _string_on_wall(integrands, boundary=False):
    """A triangle body in the plane with one edge on the line y = 0, as a constraint or as a
    parametric boundary, carrying the given energy and content integrands."""
    if boundary:
        return ("string\nspace_dimension 2\nboundary 1 parameters 1\nx1: p1\nx2: 0\n" + integrands
                + "vertices\n1 0 boundary 1 fixed\n2 1 boundary 1 fixed\n3 0.5 0.6\n"
                "edges\n1 1 2 boundary 1\n2 2 3\n3 3 1\nfaces\n1 1 2 3\nbodies\n1 1 volume 0.3\n")
    return ("string\nspace_dimension 2\nconstraint 1\nformula: y = 0\n" + integrands
            + "vertices\n1 0 0 constraint 1\n2 1 0 constraint 1\n3 0.5 0.6\n"
            "edges\n1 1 2 constraint 1\n2 2 3\n3 3 1\nfaces\n1 1 2 3\nbodies\n1 1 volume 0.3\n")


_PERIMETER = 1 + 2 * math.sqrt(0.61)
# name: (datafile, the error expected, or the total energy expected). A constraint's or a
# boundary's energy and content share one number of components: 1, a value at each vertex in
# the string model, or the space dimension, a vector integrated along edges. On the constraint
# both integrals vanish but e1: 1+x, which adds 1 and 2 at the two vertices.
COMPONENT_COUNTS = {
    "energy_2_content_1": (_string_on_wall("energy:\ne1: -y\ne2: x\ncontent:\nc1: y\n"), "ERROR 1695"),
    "content_1_energy_2": (_string_on_wall("content:\nc1: y\nenergy:\ne1: -y\ne2: x\n"), "ERROR 1695"),
    "energy_1_content_2": (_string_on_wall("energy:\ne1: -y\ncontent:\nc1: y\nc2: x\n"), "ERROR 1695"),
    "content_2_energy_1": (_string_on_wall("content:\nc1: y\nc2: x\nenergy:\ne1: -y\n"), "ERROR 1695"),
    "energy_1_content_1": (_string_on_wall("energy:\ne1: 1+x\ncontent:\nc1: x\n"), _PERIMETER + 3),
    "content_1_energy_1": (_string_on_wall("content:\nc1: x\nenergy:\ne1: 1+x\n"), _PERIMETER + 3),
    "energy_2_content_2": (_string_on_wall("energy:\ne1: -y\ne2: x\ncontent:\nc1: y\nc2: x\n"), _PERIMETER),
    "boundary_energy_2_content_1": (_string_on_wall("energy:\ne1: -y\ne2: x\ncontent:\nc1: y\n", True),
                                    "ERROR 1381"),
    "boundary_content_1_energy_2": (_string_on_wall("content:\nc1: y\nenergy:\ne1: -y\ne2: x\n", True),
                                    "ERROR 1381"),
    "boundary_energy_1_content_1": (_string_on_wall("energy:\ne1: 1+x\ncontent:\nc1: x\n", True), _PERIMETER + 3),
    "soapfilm_content_3_energy_1": ("constraint 1\nformula: z = 0\ncontent:\nc1: 0\nc2: 0\nc3: x*y\n"
                                    "energy:\ne1: x\n" + _TETRAHEDRON, "ERROR 1695"),
}


def component_counts_case(exe, name):
    """A constraint or boundary whose energy and content integrands have different numbers of
    components must be refused when read, in either order: they share one count, and the old
    reader only warned, or with content first said nothing, then evaluated components that were
    never given (an internal error) or dropped ones that were. Matching counts must load and give
    the energy expected."""
    model, expected = COMPONENT_COUNTS[name]
    r = written_model(exe, model, 'printf "@@ST energy %.15g\\n", total_energy\ng 2\n'
                      'printf "@@ST after %d\\n", 6*7\n', timeout=20)
    yield "survives", r.ended, r.why()
    bad = re.search(r"[Ii]nternal error.*", r.out)
    yield "no internal error", not bad, bad.group(0) if bad else ""
    if isinstance(expected, str):
        found = re.search(rf"{expected}.*", r.out)
        yield "refused", bool(found), (re.findall(r"(?:ERROR|WARNING) \d+.*", r.out) or ["no message"])[0]
        yield "not loaded", r.state("energy") is None, f"{r.state('energy')}"
    else:
        got = r.state("energy")
        yield "energy", got is not None and abs(got[0] - expected) < 1e-12, f"{got}, expected {expected}"
        error = re.search(r"ERROR \d+.*", r.out)
        yield "no error", not error, error.group(0) if error else ""
        yield "takes commands after", r.state("after") == [42.0], ""
    return r


_SIMPLEX_EDGE_POINTS = {1: (0, 0, 0.1), 2: (1, 0.1, 0), 3: (1.1, 1, 0.2), 4: (0, 1, 0)}
_SIMPLEX_EDGE_SHEET = ("simplex_representation\nconstraint 1\nformula: z = 10\nenergy:\ne1: y*z+1\ne2: x^2\ne3: x*y\n"
                       "vertices\n" + "".join(f"{k} {x} {y} {z}\n" for k, (x, y, z) in _SIMPLEX_EDGE_POINTS.items())
                       + "edges\n1 1 2 constraint 1\n2 2 3 constraint 1\nfaces\n1 1 2 3\n2 1 3 4\n")
_SIMPLEX_EDGE_TETRAHEDRON = ("simplex_representation\nsurface_dimension 3\nconstraint 1\nformula: z = 10\n"
                             "energy:\ne1: 1\ne2: 0\ne3: 0\nvertices\n1 0 0 0\n2 1 0 0\n3 0 1 0\n4 0.3 0.3 1\n"
                             "edges\n1 1 2 3 constraint 1\nfaces\n1 1 2 3 4\n")


# Integrands with values that change as the vertices move, which the forces and Hessian treat
# as constant (WARNING 6133), and with values that do not, which must load without it
MOVING_VALUES = [("facet_scalar_integral", "stiff.value*z^2"), ("facet_scalar_integral", "info.value*z^2"),
                 ("facet_scalar_integral", "stiff.pressure*z^2"),
                 ("facet_scalar_integral", "facet_normal[3]*z^2"),
                 ("vertex_scalar_integral", "vertexnormal[3]*z^2"),
                 ("edge_scalar_integral", "edge_vector[1]*x")]
STEADY_VALUES = [("facet_scalar_integral", "(stiff.modulus+stiff.target+fa[2]+original+density+color)*z^2"),
                 ("vertex_scalar_integral", "(va[3]+(on_constraint 1)+(hit_constraint 1)+fixed)*z^2"),
                 ("edge_scalar_integral", "(ea[1]+density+(on_constraint 1))*x")]


def moving_values_case(exe):
    """Method integrands may use element values. Those that change as the vertices move, such
    as a quantity's value or a facet normal, enter the energy but not its derivatives, so the
    forces and Hessian are wrong; loading such an integrand must warn. Values that stay put
    must not be warned about."""
    head = quantity_methods.ELEMENT_VALUES + quantity_methods.STIFF + \
        "quantity info info_only method facet_area global\n"
    for warned, cases in ((True, MOVING_VALUES), (False, STEADY_VALUES)):
        for method, integrand in cases:
            name = integrand.split("*")[0].strip("()").split("+")[0]
            r = written_model(exe, quantity_methods.sheet(
                head + f"quantity probe energy method {method} global\nscalar_integrand: {integrand}\n"),
                'printf "@@ST e %.15g\\n", total_energy\n', timeout=20)
            yield f"{name}/survives", r.ended, r.why()
            yield f"{name}/evaluates", r.state("e") is not None, r.why()
            found = "WARNING 6133" in r.out
            yield (f"{name}/{'warned' if warned else 'not warned'}", found == warned,
                   next((l for l in r.out.splitlines() if "WARNING 6133" in l), "no WARNING 6133"))


def _diffusion_film(head=""):
    """Two unit cubes side by side, bodies 1 and 2, sharing the face x = 1."""
    V = {(x, y, z): 1 + 4 * x + 2 * y + z for x in range(3) for y in range(2) for z in range(2)}
    E, F = {}, []

    def edge(a, b):
        if (b, a) in E:
            return -E[(b, a)]
        return E.setdefault((a, b), len(E) + 1)

    def quad(*ps):  # counterclockwise about its normal
        vs = [V[p] for p in ps]
        F.append([edge(vs[i], vs[(i + 1) % 4]) for i in range(4)])
        return len(F)
    bodies = [[], []]
    for x0 in (0, 1):
        x1 = x0 + 1
        bodies[x0] += [quad((x0, 0, 0), (x0, 1, 0), (x1, 1, 0), (x1, 0, 0)),
                 quad((x0, 0, 1), (x1, 0, 1), (x1, 1, 1), (x0, 1, 1)),
                 quad((x0, 0, 0), (x1, 0, 0), (x1, 0, 1), (x0, 0, 1)),
                 quad((x0, 1, 0), (x0, 1, 1), (x1, 1, 1), (x1, 1, 0))]
    bodies[0].append(quad((0, 0, 0), (0, 0, 1), (0, 1, 1), (0, 1, 0)))
    shared = quad((1, 0, 0), (1, 1, 0), (1, 1, 1), (1, 0, 1))
    bodies[0].append(shared)
    bodies[1] += [-shared, quad((2, 0, 0), (2, 1, 0), (2, 1, 1), (2, 0, 1))]
    return (head + "vertices\n" + "".join(f"{i} {x} {y} {z}\n" for (x, y, z), i in V.items())
            + "edges\n" + "".join(f"{i} {a} {b}\n" for (a, b), i in E.items())
            + "faces\n" + "".join(f"{i} {' '.join(map(str, f))}\n" for i, f in enumerate(F, 1))
            + "bodies\n" + "".join(f"{i} {' '.join(map(str, b))} volume {v}\n"
                                   for i, b, v in ((1, bodies[0], 1), (2, bodies[1], 1.5))))


def _diffusion_string(head="", loose=False, empty=False):
    """Two unit squares, cells of bodies 1 and 2, sharing an edge. With loose, an edge in no
    cell comes first; with empty, a third square with no body lies against the first, so that
    their edge must lose gas to the ambient pressure (it was once skipped)."""
    t = head + "string\nspace_dimension 2\nvertices\n1 0 0\n2 1 0\n3 2 0\n4 0 1\n5 1 1\n6 2 1\n"
    t += "7 3 0\n" if loose else ""
    t += "8 -1 0\n9 -1 1\n" if empty else ""
    t += "edges\n" + ("1 3 7\n" if loose else "")
    t += "".join(f"{i + 2} {a} {b}\n" for i, (a, b) in enumerate(
        [(1, 2), (2, 5), (5, 4), (4, 1), (2, 3), (3, 6), (6, 5)]))
    t += "10 8 1\n11 4 9\n12 9 8\n" if empty else ""
    t += "faces\n" + ("1 10 -5 11 12\n" if empty else "") + "2 2 3 4 5\n3 6 7 8 -3\n"
    return t + "bodies\n1 2 volume 1\n2 3 volume 1.5\n"


# name: (commands, expected (check errors, body 1 volume, body 2 volume, edge 3 frontbody,
# edge 3 backbody, edge 2 frontbody, edge 2 backbody), error expected)
STRING_EDGE_BODIES = {
    # edge 3 bounds only cell 1: unsetting freed its only facet-edge, leaving the edge on it
    "unset_lone": ("unset edge[3] frontbody", (0, 0, 1, 0, 0, 1, 2), None),
    "unset_lone_and_back": ("unset edge[3] frontbody; set edge[3] frontbody 1", (0, 1, 1, 1, 0, 1, 2), None),
    "unset_lone_quantities": ("convert_to_quantities; unset edge[3] frontbody; recalc",
                              (0, 0, 1, 0, 0, 1, 2), None),
    # edge 3 does not join cell 2's chain: it was put on the edge anyway, off the chain
    "set_unlinkable": ("set edge[3] backbody 2", (0, 1, 1, 1, 0, 1, 2), 2058),
    "set_reversed": ("unset edge[3] frontbody; set edge[3] backbody 1", (0, 0, 1, 0, 0, 1, 2), 2058),
    # edge 2 is shared by both cells
    "shared_front": ("unset edge[2] frontbody; set edge[2] frontbody 1", (0, 1, 1, 1, 0, 1, 2), None),
    "shared_back": ("unset edge[2] backbody; set edge[2] backbody 2", (0, 1, 1, 1, 0, 1, 2), None),
    "two_ends": ("unset edge[1] frontbody; unset edge[2] frontbody; set edge[2] frontbody 1; "
                 "set edge[1] frontbody 1", (0, 1, 1, 1, 0, 1, 2), None),
}


def string_edge_bodies_case(exe):
    """Setting and unsetting the body on one side of an edge in the string model takes the edge
    off a cell's chain of edges or puts it back. The surface must stay consistent (no errors
    from check), the cell areas must follow, and an edge that cannot join the chain must be
    refused without a change."""
    show = ('check\nprintf "@@ST state %d %.10g %.10g %d %d %d %d\\n", check_count, body[1].volume, '
            'body[2].volume, edge[3].frontbody, edge[3].backbody, edge[2].frontbody, edge[2].backbody\n')
    for name, (commands_, want, code) in STRING_EDGE_BODIES.items():
        r = written_model(exe, _diffusion_string(), mark("RUN") + commands_ + "\n" + show, timeout=30)
        yield f"{name}/survives", r.ended, r.why()
        got = r.state("state")
        yield f"{name}/state", got is not None and len(got) == 7 and all(
            abs(a - b) < 1e-9 for a, b in zip(got, want)), f"got {got}, expected {list(want)}"
        if code:
            yield f"{name}/refused", f"ERROR {code}" in r.between("RUN"), f"no ERROR {code}"
        bad = re.search(r"Bad chain.*|not reached.*|do not link.*", r.between("RUN"))
        yield f"{name}/consistent", not bad, bad.group(0) if bad else ""


# name: (datafile, coefficient of each element, ambient pressure)
DIFFUSION = {
    "film": (_diffusion_film(), "diffusion_coeff", 0),
    "film_attribute": (_diffusion_film("define facet attribute facet_diffusion real\n"),
                       "ff.facet_diffusion", 0),
    "film_ideal_gas": (_diffusion_film("pressure 10\n"), "diffusion_coeff", 10),
    "string": (_diffusion_string(), "diffusion_coeff", 0),
    "string_attribute": (_diffusion_string("define edge attribute edge_diffusion real\n"),
                         "ff.edge_diffusion", 0),
    "string_ideal_gas": (_diffusion_string("pressure 10\n"), "diffusion_coeff", 10),
    "string_loose_edge": (_diffusion_string(loose=True), "diffusion_coeff", 0),
    "string_empty_cell": (_diffusion_string(empty=True), "diffusion_coeff", 0),
}


def diffusion_case(exe):
    """Gas diffusion (diffuse.c). In one iteration each facet (edge in the string model) must
    move scale*coefficient*area*(pressure difference) of target volume from the body on its
    higher-pressure side to the other, the outside being at the ambient pressure, with the
    pressures of before the step. The coefficient is diffusion_coeff, or the element's
    facet_diffusion or edge_diffusion attribute if it is defined; an attribute not of type
    real must be refused. In the string model, edges on the outside once ignored the ambient
    pressure of the ideal gas model, and an edge whose first cell had no body was skipped."""
    show = ('printf "@@ST {} %.15g %.15g %.15g %.15g\\n", body[1].target, body[2].target, '
            'body[1].pressure, body[2].pressure\n')
    for name, (text, coeff, ambient) in DIFFUSION.items():
        string = name.startswith("string")
        kind = "edge" if string else "facet"
        bodies = ("foreach ff.facet gg do printf \" %d\", gg.frontbody+gg.backbody" if string
                  else 'printf " %d %d", ff.frontbody, ff.backbody')
        dump = (f'foreach {kind} ff do {{ printf "@@F %.15g %.15g", ff.{"length" if string else "area"}, '
                f'{coeff}; {bodies}; printf "\\n" }}\n')
        script = ("m 0.02\ng 3\n" + (f"set {kind} {kind}_diffusion 0.2+0.03*id\n" if "attribute" in name else "")
                  + "diffusion_coeff := 0.3\n" + show.format("before") + dump + "g\n" + show.format("after"))
        r = written_model(exe, text, script, timeout=30)
        yield f"{name}/survives", r.ended, r.why()
        before, after = r.state("before"), r.state("after")
        if before is None or after is None:
            yield f"{name}/targets", False, r.why()
            continue
        pressure = {0: ambient, 1: before[2], 2: before[3]}
        target = {1: before[0], 2: before[1]}
        for line in re.findall(r"@@F ([^\n]*)", r.out):
            measure, k, *sides = line.split()
            sides = [int(s) for s in sides if int(s)] if string else [int(s) for s in sides]
            if not sides:
                continue
            a, b = (sides + [0])[:2]
            mass = 0.02 * float(k) * float(measure) * (pressure[a] - pressure[b])
            if a:
                target[a] -= mass
            if b:
                target[b] += mass
        got = (after[0], after[1])
        yield (f"{name}/targets", all(abs(g - target[i + 1]) < 1e-12 for i, g in enumerate(got)),
               f"{got}, expected {(target[1], target[2])}; before {before}")
    for kind, model in (("facet", _diffusion_film), ("edge", _diffusion_string)):
        r = written_model(exe, model(f"define {kind} attribute {kind}_diffusion integer\n"),
                          'diffusion_coeff := 0.3\ng\nprintf "@@ST alive 1\\n"\n', timeout=30)
        yield f"{kind}_integer_attribute/survives", r.ended and r.state("alive") is not None, r.why()
        yield f"{kind}_integer_attribute/refused", "ERROR 6134" in r.out, "no ERROR 6134"


def _wall(name, z, options=""):
    return f"boundary {name} parameters 1 {options}\nx1: p1\nx2: 0\nx3: {z}\n"


# Boundaries declared by name and by number in different orders: (declarations, the boundary
# of each vertex). A numbered boundary takes the slot of a named one, which moves to a free slot.
BOUNDARY_ORDERS = {
    "named_then_numbered": (_wall("wall", 5) + _wall(1, 7), ("wall", "1")),
    "two_named_then_numbered": (_wall("aa", 5) + _wall("bb", 6) + _wall(1, 7) + _wall(2, 8),
                                ("aa", "bb", "1", "2")),
    "forward_named": ("boundary wall;\n" + _wall(1, 7) + _wall("wall", 5), ("wall", "1")),
    "forward_numbered": ("boundary 1;\n" + _wall("wall", 5) + _wall(1, 7), ("wall", "1")),
    "numbered_gap": (_wall(3, 9) + _wall("wall", 5) + _wall(1, 7) + _wall(2, 8),
                     ("wall", "1", "2", "3")),
    "options": (_wall(1, 7, "convex content_rank 2 nonwall partner_hitting"), ("1", "1")),
}


def boundary_declarations_case(exe):
    """Boundaries in the datafile: named and numbered ones in any order, forward declarations
    and options must each give their vertices the right boundary. A huge parameter count is
    refused, and once enlarged every vertex by it first, running out of memory."""
    heights = {"wall": 5, "aa": 5, "bb": 6, "1": 7, "2": 8, "3": 9}
    for name, (head, refs) in BOUNDARY_ORDERS.items():
        text = head + "vertices\n" + "".join(f"{i + 1} 0.{i + 1} boundary {b}\n" for i, b in enumerate(refs))
        text += "edges\n" + "".join(f"{i + 1} {i + 1} {i + 2}\n" for i in range(len(refs) - 1))
        r = written_model(exe, text, 'foreach vertex vv do printf "@@ST v%d %.15g %d\\n", vv.id, vv.z, '
                          'vv.on_boundary 1\n', timeout=20)
        yield f"{name}/loads", r.ended and "ERROR" not in r.out, r.why()
        got = [r.state(f"v{i + 1}") for i in range(len(refs))]
        want = [[heights[b], int(b == "1")] for b in refs]
        yield f"{name}/vertices", got == want, f"{got}, expected {want}"
    with tempfile.TemporaryDirectory(prefix="evbdry_") as tmp:
        model = Path(tmp) / "huge.fe"
        model.write_text(datafiles.BROKEN["boundary_huge_parameter_count"][0])
        r = evolver(exe, model, "", timeout=60, memory=1 << 30)
    yield "huge_parameter_count/survives", r.rc is not None and r.rc >= 0, r.why()
    yield "huge_parameter_count/no internal error", "Internal error" not in r.out, \
        next((l for l in r.out.splitlines() if "Internal error" in l), "")


def _circle_through(p, q, s):
    (ax, ay), (bx, by), (cx, cy) = p, q, s
    d = 2 * (ax * (by - cy) + bx * (cy - ay) + cx * (ay - by))
    ux = ((ax * ax + ay * ay) * (by - cy) + (bx * bx + by * by) * (cy - ay) + (cx * cx + cy * cy) * (ay - by)) / d
    uy = ((ax * ax + ay * ay) * (cx - bx) + (bx * bx + by * by) * (ax - cx) + (cx * cx + cy * cy) * (bx - ax)) / d
    return ux, uy, math.hypot(ax - ux, ay - uy)


def refine_boundary_case(exe):
    """Refining a string on a circular boundary, from parameter 0.3 to 2.4, in the quadratic
    model and Lagrange orders 2 and 3, with interp_bdry_param off and on: every vertex must be
    on the circle at its parameter, and the length must stay 2.1. With interp_bdry_param, new
    Lagrange nodes once took the mean of their neighbor and the far end of the edge, so that the
    string doubled back. With circular_arc_draw, the new midpoints of a quadratic edge must lie
    on its arc, halfway along each half."""
    n, a0, a1 = 6, 0.3, 2.4
    text = ("string\nspace_dimension 2\nboundary 1 parameters 1\nx1: cos(p1)\nx2: sin(p1)\nvertices\n"
            + "".join(f"{i + 1} {a0 + (a1 - a0) * i / (n - 1)} boundary 1{' fixed' if i in (0, n - 1) else ''}\n"
                      for i in range(n))
            + "edges\n" + "".join(f"{i + 1} {i + 1} {i + 2} boundary 1\n" for i in range(n - 1)))
    show = ('foreach vertex vv where on_boundary 1 do printf "@@V %.17g %.17g %.17g\\n", vv.x, vv.y, vv.p1\n'
            'printf "@@ST length %.15g\\n", total_length\n')
    for model in ("quadratic", "lagrange 2", "lagrange 3"):
        for interp in ("off", "on"):
            name = f"{model.replace(' ', '')}_interp_{interp}"
            r = written_model(exe, text, f"{model}\ninterp_bdry_param {interp}\nr\nr\n" + show, timeout=30)
            yield f"{name}/survives", r.ended, r.why()
            points = [tuple(map(float, l.split())) for l in re.findall(r"@@V ([^\n]*)", r.out)]
            off = max((math.hypot(x - math.cos(p), y - math.sin(p)) for x, y, p in points), default=1)
            yield f"{name}/on the circle", len(points) > 20 and off < 1e-12, f"{len(points)} vertices, {off:.3g} off"
            length = (r.state("length") or [0])[0]
            yield f"{name}/length", abs(length - (a1 - a0)) < 1e-5, f"{length}, arc {a1 - a0}"

    arc = "string\nspace_dimension 2\nvertices\n1 0 0 fixed\n2 1 0.3 fixed\n3 2 0 fixed\nedges\n1 1 2\n2 2 3\n"
    dump = 'foreach vertex vv do printf "@@{} %d %.17g %.17g\\n", vv.id, vv.x, vv.y\n'
    r = written_model(exe, arc, "quadratic\nset vertex y y+0.1 where id > 3\nrecalc\n" + dump.format("A")
                      + "circular_arc_draw on\nr\n" + dump.format("B"), timeout=30)
    yield "circular_arc/survives", r.ended, r.why()
    before, after = ({int(i): (float(x), float(y)) for i, x, y in re.findall(rf"@@{t} (\d+) (\S+) (\S+)", r.out)}
                     for t in ("A", "B"))
    # quadratic midpoints of edges 1 and 2 are vertices 4 and 5; the new ones 6 to 9 split them
    if len(before) == 5 and len(after) == 9:
        arcs = [(_circle_through(before[1], before[4], before[2]), (1, 4), (4, 2)),
                (_circle_through(before[2], before[5], before[3]), (2, 5), (5, 3))]
        for v in range(6, 10):
            p = after[v]
            ok = False
            for (ux, uy, rr), *halves in arcs:
                if abs(math.hypot(p[0] - ux, p[1] - uy) - rr) < 1e-12:
                    ok = any(abs(math.dist(p, after[a]) - math.dist(p, after[b])) < 1e-12 for a, b in halves)
            yield f"circular_arc/vertex {v}", ok, f"{p}"
    else:
        yield "circular_arc/vertices", False, f"{len(before)} then {len(after)} vertices"


def delete_edge_refusals_case(exe):
    """delete on an edge of the cube: done, and said with verbose; refused in the Lagrange
    model, on a fixed edge, and between vertices on different constraints. Each time the
    counts must be as expected and check must pass."""
    show = 'printf "@@ST {} %d %d %d\\n", vertex_count, edge_count, facet_count\n'
    walls = "constraint 1\nformula: x = 0\nconstraint 2\nformula: y = 0\n"
    on_walls = (walls + datafiles.CUBE.replace("1  0.0 0.0 0.0", "1  0.0 0.0 0.0 constraint 1", 1)
                .replace("2  1.0 0.0 0.0", "2  1.0 0.0 0.0 constraint 2", 1))
    for name, text, setup, deleted, said in (
            ("plain", datafiles.CUBE, "verbose on\n", True, "Deleting edge 1"),
            ("lagrange", datafiles.CUBE, "lagrange 2\n", False, "ERROR 1342"),
            ("fixed", datafiles.CUBE, "set edge[1] fixed\n", False, ""),
            ("constraints", on_walls, "verbose on\n", False, "Can't delete edge 1 due to conflicting")):
        r = written_model(exe, text, setup + show.format("before") + "delete edge[1]\n" + show.format("after")
                          + "check\n", timeout=30)
        yield f"{name}/survives", r.ended, r.why()
        before, after = r.state("before"), r.state("after")
        want = [before[0] - 1, before[1] - 3, before[2] - 2] if (before and deleted) else before
        yield f"{name}/counts", before is not None and after == want, f"{before} -> {after}"
        yield f"{name}/message", said in r.out, f"no {said!r}"
        yield f"{name}/check", not re.search(r"(?m)^(?:Vertex|Edge|Facet|Body) \d+ ", r.out), ""


def pop_disjoin_case(exe):
    """Popping a string vertex where four cells meet, two opposite ones of one body. Normally a
    new edge joins two new vertices; with pop_disjoin the vertex splits into two and the body's
    two cells merge, with no new edge. The bodies must then evolve back to their volumes, and check must pass."""
    text = ("string\nspace_dimension 2\nvertices\n1 0 0\n2 1 0 fixed\n3 0 1 fixed\n4 -1 0 fixed\n"
            "5 0 -1 fixed\n6 1 1 fixed\n7 -1 1 fixed\n8 -1 -1 fixed\n9 1 -1 fixed\n"
            "edges\n1 1 2\n2 1 3\n3 1 4\n4 1 5\n5 2 6\n6 6 3\n7 3 7\n8 7 4\n9 4 8\n10 8 5\n11 5 9\n12 9 2\n"
            "faces\n1 1 5 6 -2\n2 2 7 8 -3\n3 3 9 10 -4\n4 4 11 12 -1\nbodies\n1 1 3 volume 2\n2 2 volume 1\n")
    show = ('printf "@@ST {} %d %d %d %.15g %.15g\\n", vertex_count, edge_count, facet_count, '
            'body[1].volume, body[2].volume\n')
    for flag, counts in (("off", [10, 13, 4]), ("on", [10, 12, 3])):
        r = written_model(exe, text, f"pop_disjoin {flag}\n" + show.format("before") + "o\n" + show.format("popped")
                          + "g 5\n" + show.format("evolved") + "check\n", timeout=30)
        yield f"{flag}/survives", r.ended, r.why()
        popped, evolved = r.state("popped"), r.state("evolved")
        yield f"{flag}/counts", popped is not None and popped[:3] == counts, f"{popped}, expected {counts}"
        yield (f"{flag}/volumes restored", evolved is not None and abs(evolved[3] - 2) < 1e-9
               and abs(evolved[4] - 1) < 1e-9, f"{evolved}")
        yield f"{flag}/check", not re.search(r"(?m)^(?:Vertex|Edge|Facet|Body) \d+ ", r.out), ""


def simplex_edge_energy_case(exe):
    """A constraint's energy integral on the edges of a simplex surface. In dimension 2 it must be
    the integral of the vector field along the edges, exact for this quadratic integrand, and the
    same after convert_to_quantities (once it used the midpoint only, so that converting, as
    hessian does, changed the energy). In dimension 3 it must be the integrand's pairing with
    the edge's 2-vector; there convert_to_quantities and hessian must refuse, leaving the energy,
    for the method they would make is for one-dimensional edges. A density on a simplex edge,
    which the model ignores, must be warned about."""
    show = 'printf "@@ST {} %.15g %.15g\\n", total_energy, total_area\n'
    r = written_model(exe, _SIMPLEX_EDGE_SHEET, show.format("native") + "convert_to_quantities\nrecalc\n"
                      + show.format("converted"), timeout=20)
    yield "survives", r.ended, r.why()
    P = _SIMPLEX_EDGE_POINTS
    gauss = [(0.5 - 0.5 * math.sqrt(0.6), 5 / 18), (0.5, 8 / 18), (0.5 + 0.5 * math.sqrt(0.6), 5 / 18)]
    integral = 0.0
    for a, b in ((1, 2), (2, 3)):
        d = [P[b][i] - P[a][i] for i in range(3)]
        for t, w in gauss:
            x, y, z = (P[a][i] + t * d[i] for i in range(3))
            integral += w * _dot((y * z + 1, x * x, x * y), d)
    native, converted = r.state("native"), r.state("converted")
    yield ("edge integral", native is not None and abs(native[0] - native[1] - integral) < 1e-12,
           f"{native[0] - native[1] if native else None}, exact {integral}")
    yield ("same after convert_to_quantities", native is not None and converted is not None
           and abs(native[0] - converted[0]) < 1e-12, f"{native} -> {converted}")
    for command in ("convert_to_quantities\nrecalc", "hessian"):
        name = command.split()[0]
        r = written_model(exe, _SIMPLEX_EDGE_TETRAHEDRON, show.format("native") + command + "\n"
                          + show.format("after") + 'printf "@@ST quantities %d\\n", quantities_only\n', timeout=20)
        yield f"dimension 3/{name}/survives", r.ended, r.why()
        native, after = r.state("native"), r.state("after")
        # the edge is the triangle 1 2 3 in z = 0, of area 1/2; e1 pairs with its x-y part
        yield (f"dimension 3/{name}/edge integral", native is not None and abs(native[0] - native[1] - 0.5) < 1e-12,
               f"{native}")
        yield f"dimension 3/{name}/refused", "ERROR 6132" in r.out, "no ERROR 6132"
        yield (f"dimension 3/{name}/energy kept", after == native and r.state("quantities") == [0.0],
               f"{native} -> {after}, quantities_only {r.state('quantities')}")
    r = written_model(exe, _SIMPLEX_EDGE_SHEET.replace("2 2 3 constraint 1", "2 2 3 density 2"),
                      show.format("native"), timeout=20)
    yield "density warned", "WARNING 6131" in r.out, "no WARNING 6131"
    return r


def dump_reload_case(exe, name):
    """The surface must be the same after dumping and reloading, to 1e-12, and after g 5 on
    both, to 1e-8; and dumping the reloaded surface must give the same file."""
    model, setup = DUMPS[name]
    sums = DUMP_SUMS.get(name, "0")
    show = ('printf "@@ST {} %.15g %.15g %d %d %d %d %.15g %.15g\\n",total_energy,'
            "sum(body,volume),vertex_count,edge_count,facet_count,body_count,sum(vertex,x+2*y),"
            + sums + "\n").format
    with tempfile.TemporaryDirectory(prefix="evdump_") as tmp:
        dumps = [Path(tmp) / f"{k}.dmp" for k in range(3)]
        first = evolver(exe, model, setup + show("start") + f'dump "{dumps[0]}"\ng 5\n' + show("moved"),
                        memory=1 << 30, timeout=180)
        yield "survives", first.ended, first.why()
        yield "dumps", dumps[0].exists(), "no dump file"
        if not dumps[0].exists():
            return first
        again = evolver(exe, dumps[0], show("start") + f'dump "{dumps[1]}"\ng 5\n' + show("moved"),
                        memory=1 << 30, timeout=180)
        yield "reload survives", again.ended, again.why()
        err = re.search(r"ERROR:? \d+.*", again.out)
        yield "reloads", not err, err.group(0) if err else ""
        yield ("same surface", *close(again.state("start"), first.state("start"), 1e-12))
        yield ("evolves alike", *close(again.state("moved"), first.state("moved"), 1e-8))
        if dumps[1].exists():
            evolver(exe, dumps[1], f'dump "{dumps[2]}"\n', memory=1 << 30, timeout=180)
        same = dumps[2].exists() and dump_text(dumps[1]) == dump_text(dumps[2])
        detail = ""
        if dumps[2].exists() and not same:
            changed = [(a, b) for a, b in zip(dump_text(dumps[1]), dump_text(dumps[2])) if a != b]
            detail = f"first change {changed[:1]}" if changed else "different lengths"
        yield "dump of the reload is the same", same, detail
    return again


def triangle_area(a, b, c):
    u, v = [b[i] - a[i] for i in range(3)], [c[i] - a[i] for i in range(3)]
    return 0.5 * math.hypot(u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0])


def read_off(path):
    """Vertices and faces of a text OFF file (P 6)."""
    t = path.read_text().split()
    if not t or t[0] != "OFF":
        return [], []
    nv, nf = int(t[1]), int(t[2])
    k = 4
    verts = [tuple(map(float, t[k + 3 * i:k + 3 * i + 3])) for i in range(nv)]
    k += 3 * nv
    faces = []
    for _ in range(nf):
        n = int(t[k])
        faces.append(tuple(int(v) for v in t[k + 1:k + 1 + n]))
        k += 1 + n
    return verts, faces


def read_binary_off(path):
    """Vertices, faces and edges (with colors) of a binary OFF file (P 7)."""
    data = path.read_bytes()
    head, _, rest = data.partition(b"\n")
    if not head.startswith(b"OFF BINARY"):
        return [], [], []
    opacity = b"OPACITY" in head
    nv, nf, ne = struct.unpack_from("3i", rest, 0)
    k = 12
    verts = [struct.unpack_from("3f", rest, k + 12 * i) for i in range(nv)]
    k += 12 * nv
    faces = []
    for _ in range(nf):
        faces.append(struct.unpack_from("5i", rest, k)[1:4])
        k += 20 + 4 * opacity
    edges = [struct.unpack_from("4i", rest, k + 16 * i)[1:] for i in range(ne)]
    return verts, faces, edges


def read_quad(path):
    """The first three corners of each quadrilateral of an OOGL CPOLY file (P 2)."""
    t = path.read_text().split()
    if not t or t[0] != "CPOLY":
        return []
    nums = [float(v) for v in t[1:]]
    return [[nums[i + 7 * j:i + 7 * j + 3] for j in range(3)] for i in range(0, len(nums), 28)]


def read_softimage(path):
    """Vertices by number and triangles of a Softimage .def file (P 5)."""
    t = path.read_text()
    vs = t.partition("vertex")[2].split()
    n = int(vs[0])
    verts = {int(vs[1 + 4 * i]): tuple(map(float, vs[2 + 4 * i:5 + 4 * i])) for i in range(n)}
    ps = t.partition("polygon")[2].split()  # a count, then four numbers per facet: three corners and one again
    return verts, [tuple(int(v) for v in ps[1 + 4 * i:4 + 4 * i]) for i in range(int(ps[0]))]


EXPORTS = {  # name: (sample, torus display mode, how many times each facet is drawn)
    # Softimage files have the stored surface, not the displayed one, so they are checked on the cube.
    "cube": ("cube.fe", "", 1),
    "torus_raw": ("twointor.fe", "raw_cells", 1),
    "torus_clipped": ("twointor.fe", "clipped", 1),
    "torus_connected": ("twointor.fe", "connected", 2),
    "foam_clipped": ("phelanc.fe", "clipped", 1),
}


def export_case(exe, model, mode, copies):
    """The graphics files written by P have the displayed triangles, so their areas must add up
    to the area of the surface (twice it in connected mode, where each facet is drawn for both of
    its bodies). Clipping leaves pieces of no area, which the OFF file drops, with any whose
    corners are closer than about 1e-6. The triangle file and PostScript go through the painter,
    which leaves out what is outside its view."""
    with tempfile.TemporaryDirectory(prefix="evexport_") as tmp:
        d = Path(tmp)
        script = ((mode + "\n" if mode else "") + 'printf "@@ST area %.15g\\n", total_area\n'
                  + f"P 6\n{d}/s.off\nP 7\n{d}/s.boff\nP 2\n{d}/s\nn\na\nn\nn\n"
                  + f"P 5\n{d}/s\nP 4\n{d}/s.tri\nP 3\nn\nn\nn\n{d}/s\n")
        r = evolver(exe, SAMPLES / model, script, timeout=120)
        yield "survives", r.ended, r.why()
        err = re.search(r"(?:ERROR|WARNING) \d+.*", r.out)
        yield "no error", not err, err.group(0) if err else ""
        area = r.state("area")
        want = [copies * area[0]] if area else None
        files = {name: d / name for name in ("s.off", "s.boff", "s.quad", "s.def", "s.tri", "s.ps")}
        missing = [n for n, p in files.items() if not p.exists()]
        yield "files written", not missing, f"missing {missing}"
        if missing or not want:
            return r
        verts, faces = read_off(files["s.off"])
        yield ("OFF area", *close([sum(triangle_area(*(verts[v] for v in f)) for f in faces)], want, 1e-5))
        quads = read_quad(files["s.quad"])
        yield ("OOGL area", *close([sum(triangle_area(*q) for q in quads)], want, 1e-9))
        drawn = [q for q in quads if min(math.dist(q[i], q[i - 1]) for i in range(3)) > 1e-5]
        yield "OFF has the drawn triangles", len(drawn) <= len(faces) <= len(quads), \
            f"{len(faces)}, of {len(drawn)} to {len(quads)}"
        if not mode:
            sverts, stris = read_softimage(files["s.def"])
            yield ("Softimage area",
                   *close([sum(triangle_area(*(sverts[v] for v in t)) for t in stris)], want, 1e-9))
        bverts, bfaces, _ = read_binary_off(files["s.boff"])
        # binary coordinates are divided by the size of the surface
        span = lambda vs: max(v[0] for v in vs) - min(v[0] for v in vs)
        scale = span(verts) / span(bverts) if bverts and span(bverts) else 0
        yield ("binary OFF area",
               *close([scale ** 2 * sum(triangle_area(*(bverts[v] for v in f)) for f in bfaces)], want, 1e-5))
        lines = files["s.tri"].read_text().splitlines()
        ps = files["s.ps"].read_text()
        fills = len(re.findall(r" f[ab] ", ps))
        yield "PostScript", ps.startswith("%!PS") and "showpage" in ps, ps[:40]
        yield "painter files agree", 0 < fills == len(lines) <= len(quads), \
            f"{fills} facets in PostScript, {len(lines)} lines, {len(quads)} facets"
        if not mode:
            yield "painter draws all", len(lines) == len(quads), f"{len(lines)} of {len(quads)}"
    return r


def export_string_case(exe):
    """A string model has no facets: the film formats are refused, an OFF file is empty, and
    the binary OFF file and the triangle file have every edge, in its color. The triangle file
    crashed, the OFF file was written from an empty list, binary OFF edges took the color of
    the first edge, and Softimage wrote a third coordinate that the vertices do not have."""
    with tempfile.TemporaryDirectory(prefix="evexport_") as tmp:
        d = Path(tmp)
        script = ("set edge color red\n" + 'printf "@@ST edges %d\\n", edge_count\n'
                  + f"P 1\nP 2\nP 5\nP 6\n{d}/s.off\nP 7\n{d}/s.boff\nP 4\n{d}/s.tri\nP 3\nn\nn\n{d}/s\n")
        r = evolver(exe, SAMPLES / "slidestr.fe", script, timeout=60)
        yield "survives", r.ended, r.why()
        yield "film formats refused", all(f"ERROR {n}" in r.out for n in (1001, 1002, 6130)), ""
        edges = r.state("edges")
        verts, faces = read_off(d / "s.off") if (d / "s.off").exists() else (None, None)
        yield "empty OFF file", verts == [] and faces == [], f"{verts!r:.60} {faces!r:.60}"
        _, _, bedges = read_binary_off(d / "s.boff") if (d / "s.boff").exists() else ([], [], [])
        yield "binary OFF edges", edges is not None and len(bedges) == edges[0], f"{len(bedges)} of {edges}"
        colors = {e[2] for e in bedges}
        yield "binary OFF edge colors", colors == {4}, f"colors {sorted(colors)}"   # red is 4
        tri = (d / "s.tri").read_text().splitlines() if (d / "s.tri").exists() else []
        yield "triangle file edges", edges is not None and len(tri) == edges[0], f"{len(tri)} lines"
        ps = (d / "s.ps").read_text() if (d / "s.ps").exists() else ""
        yield "PostScript", ps.startswith("%!PS") and "showpage" in ps, ps[:60]
    return r


def export_short_name_case(exe):
    """PostScript adds .ps to a name without it; with a name shorter than '.ps' the check read
    before the start of the name."""
    r = evolver(exe, SAMPLES / "cube.fe", "P 3\nn\nn\nn\na\n")  # written as a.ps in a scratch folder
    yield "survives", r.ended, r.why()
    err = re.search(r"ERROR.*", r.out)
    yield "written", not err, err.group(0) if err else ""
    return r


def export_end_of_input_case(exe):
    """When input ends at the question about normal interpolation for an OOGL file, the file is
    given up. It asked again and again, without end."""
    with tempfile.TemporaryDirectory(prefix="evexport_") as tmp:
        shutil.copy(SAMPLES / "cube.fe", tmp)
        try:
            p = subprocess.run([str(exe), "cube.fe"], cwd=tmp, input=f"P 2\n{tmp}/s\n".encode(),
                               stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=30,
                               env=dict(os.environ, EVOLVERPATH=str(SAMPLES),
                                        ASAN_OPTIONS="detect_leaks=0:halt_on_error=0"))
            out, rc = p.stdout.decode(errors="replace"), p.returncode
        except subprocess.TimeoutExpired as e:
            out, rc = (e.stdout or b"").decode(errors="replace")[-2000:], None
    yield "stops", rc is not None and rc >= 0, "timed out" if rc is None else f"exit {rc}"
    yield "gives up the file", "Pixar file aborted" in out, out[-200:]
    yield "asks a few times at most", out.count("Unintelligible") < 3, f"{out.count('Unintelligible')} times"
    return Run(rc, out)


def help_entries_case(exe):
    """help finds every entry of doc/evhelp.txt and prints its first line. The entry about the
    MPI version is left out of this build on purpose."""
    text = (ROOT / "doc" / "evhelp.txt").read_text(errors="replace").replace("\r\n", "\n")
    entries = {}
    for m in re.finditer(r"^<-+ (.*?) -+>\n((?:(?!<-+ ).*\n)*)", text, re.M):
        first = next((l.strip() for l in m.group(2).splitlines() if l.strip()), "")
        entries.setdefault(m.group(1), first)
    entries.pop("MPI Evolver", None)
    names = list(entries)
    script = "".join(f'printf "@@K{i}\\n"\nhelp "{n}"\n' for i, n in enumerate(names)) + mark(f"K{len(names)}")
    script += 'help "nosuchword"\nhelp\n'
    r = evolver(exe, SAMPLES / "cube.fe", script, path=str(ROOT / "doc"), timeout=300)
    yield "survives", r.ended, r.why()
    missed = []
    for i, n in enumerate(names):
        out = r.between(f"K{i}", f"K{i + 1}")
        if not re.search(r"<-+ " + re.escape(n) + r" -+>", out) or entries[n][:40] not in out:
            missed.append(n)
    yield "every entry found", not missed, f"{len(missed)} of {len(names)} missed: {missed[:5]}"
    tail = r.between(f"K{len(names)}")
    yield "unknown word", 'Cannot find help entry for "nosuchword"' in tail, ""
    yield "command list", "Some common one-letter commands" in tail, ""
    return r


def broken_datafile_case(exe, name):
    """A broken datafile is refused with an error, or loaded with a warning; never a crash."""
    text, code, loads = datafiles.BROKEN[name]
    with tempfile.TemporaryDirectory(prefix="evbroken_") as tmp:
        model = Path(tmp) / f"{name}.fe"
        model.write_bytes(text.encode("latin-1"))
        r = evolver(exe, model, "", timeout=60)
    yield "survives", r.rc is not None and r.rc >= 0, r.why()
    first = re.search(r"(?:ERROR|WARNING) (\d+)", r.out)
    yield "message", first is not None and int(first.group(1)) == code, \
        f"first {first.group(0) if first else 'none'}, expected {code}"
    loaded = "Enter command:" in r.out
    yield "loads" if loads else "refused", loaded == loads, "loaded" if loaded else "not loaded"
    return r


def function_formula_case(exe):
    """A formula with a call of a user function left the arguments on the stack when forces were
    calculated, so the rest of the formula went wrong."""
    text = ("parameter pp = 1.7\nfunction real fn1(real uu, real vv);\n"
            "vertices\n1 .8 .6 .5\n2 1 1 1 fixed\nedges\n1 1 2 tension 0\nread\n"
            "function real fn1(real uu, real vv) { return uu^2*vv; }\n"
            "define quantity quant energy method vertex_scalar_integral global "
            "scalar_integrand: x*y+3*fn1(pp,2)*z+15*((x-.8)^2+(y-.6)^2+(z-.5)^2)\n")
    show = 'printf "@@ST {} %.17g %.17g %.17g\\n",vertex[1].x,vertex[1].y,vertex[1].z\n'
    r = written_model(exe, text, "hessian_normal off\nm\n.001\ng\n" + show.format("forces")
                      + "vertex[1].x := .8\nvertex[1].y := .6\nvertex[1].z := .5\nhessian\n"
                      + show.format("newton"))
    yield "survives the calculation", r.ended, r.why()
    slope = 3 * 1.7 ** 2 * 2
    yield ("right forces", *close(r.state("forces"), [.8 - .0006, .6 - .0008, .5 - .001 * slope], 1e-12))
    # [30 1; 1 30] (dx,dy) = (y,x)
    dx, dy = (30 * .6 - .8) / 899, (30 * .8 - .6) / 899
    yield ("right Hessian", *close(r.state("newton"), [.8 - dx, .6 - dy, .5 - slope / 30], 1e-12))
    return r


# Bodies of functions that cannot be differentiated, and what the message has to say.
NOT_DIFFERENTIABLE = {
    "print": ('print uu; return uu;', "printing"),
    "loop": ('local ss; ss := 0; foreach vertex vv do ss += uu; return ss;', "loop over elements"),
    "global": ("last := uu; return uu;", "global variable"),
    "global_array": ("kept[1] := uu; return uu;", "global array"),
    "attribute": ("vertex[2].x := uu; return uu;", "cannot be differentiated"),
    "dot": ("local mm; define mm real[2]; mm := uu; return mm*mm;", "dot product"),
    "runaway": ("if uu < -1 then return uu; return fn1(uu+1);", "more than 200 deep"),
}


def function_refused_case(exe, body, message):
    """A function that cannot be differentiated has to stop the calculation of forces with a
    message, not give wrong ones. With constant arguments it has no derivatives, so may be used."""
    text = ("parameter last = 0\ndefine kept real[2]\nfunction real fn1(real uu);\n"
            "vertices\n1 .8 .6 .5\n2 1 1 1 fixed\nedges\n1 1 2 tension 0\nread\n"
            f"function real fn1(real uu) {{ {body} }}\n"
            "define quantity quant energy method vertex_scalar_integral global "
            "scalar_integrand: x*y+{}*z\n")
    code = "7771" if "deep" in message else "7768"
    show = 'printf "@@ST vertex %.17g %.17g %.17g\\n",vertex[1].x,vertex[1].y,vertex[1].z\n'
    out = ""
    # hessian first calculates the energy, where endless recursion overflows the stack
    for command in ("g",) if "deep" in message else ("g", "hessian"):
        r = written_model(exe, text.replace("{}", "fn1(x)"), f"m\n.001\n{command}\n" + show)
        out += r.out
        yield f"survives {command}", r.ended, r.why()
        yield (f"{command} is refused", f"ERROR {code}" in r.out and message in r.out,
               "no such message")
        yield (f"{command} leaves the vertex in place", *close(r.state("vertex"), [.8, .6, .5], 0))
    # Two do not end with a constant either: endless recursion, and changing the surface
    # while its energy is calculated.
    if "deep" not in message and "vertex[2]" not in body:
        r = written_model(exe, text.replace("{}", "fn1(2)"), "m\n.001\ng\n" + show)
        out += r.out
        yield "survives constant arguments", r.ended, r.why()
        yield "constant arguments are accepted", "ERROR" not in r.out, "stopped with an error"
    return Run(0, out)


# Commands, functions and formulas that call themselves without end: definition, use.
ENDLESS = {
    "function": ("function real fn1(real uu) { return fn1(uu+1); }", "print fn1(1)"),
    "procedure": ("procedure fn1(real uu) { fn1(uu+1); }", "fn1(1)"),
    "command": ("fn1 := { print 1 }\nfn1 := { fn1 }", "fn1"),
    "attribute": ("define vertex attribute at real function { self.at := self.at; }",
                  "print vertex[1].at"),
    "energy": ("function real fn1(real uu) { return fn1(uu+1); }\ndefine quantity quant energy "
               "method vertex_scalar_integral global scalar_integrand: fn1(2)", "g"),
}


def endless_case(exe, define, use, args=()):
    """Endless recursion used all memory or the system's stack, and crashed. It has to stop with
    an error, at any prompt, and leave the surface and shallower recursion working."""
    after = 'printf "@@ST deep{} %g\\n",down(20000)\n'
    r = evolver(exe, FIXTURES / "trap_cube.fe",
                "function real down(real uu) { if uu < 1 then return 0; return down(uu-1)+1; }\n"
                + f"{define}\n{use}\n" + after.format(1) + f"{use}\nsubcommand\n{use}\n"
                + after.format(2) + "q\n" + after.format(3), args=list(args))
    yield "survives", r.ended, r.why()
    yield "stops with an error", r.out.count("ERROR 7772") >= 3, r.why()
    for i in (1, 2, 3):
        yield (f"recursion still works, {i}", *close(r.state(f"deep{i}"), [20000.0], 0))
    return r


def attribute_error_case(exe):
    """An error in the formula of an attribute left automatic recalculation off."""
    r = evolver(exe, FIXTURES / "trap_cube.fe",
                "define vertex attribute at real function { self.at := 1/(self.id-1); }\n"
                "print vertex[1].at\nvertex[1].x := 5\n"
                'printf "@@ST before %.15g\\n",total_area\nrecalc\n'
                'printf "@@ST after %.15g\\n",total_area\n')
    yield "survives", r.ended, r.why()
    yield "has the error", "ERROR 1258" in r.out, r.why()
    yield "recalculates after it", *close(r.state("before"), r.state("after"), 1e-14)
    return r


def function_integrals_case(exe, script, args=()):
    """Functions in a constraint and in edge and facet integrals, against the formulas written
    out."""
    names = {"fn1(x,y)": "(x^2*sin(y)+x*y)", "fn1(y,z)": "(y^2*sin(z)+y*z)",
             "fn2(x,y,z)": "(x^2+y^2+z^2)"}
    model = (FIXTURES / "trap_cube.fe").read_text()
    states, out = [], ""
    for inline in (False, True):
        extra = ("function real fn1(real uu, real vv) { local ss; ss := uu*vv; "
                 "return uu^2*sin(vv) + ss; }\n"
                 "function real fn2(real uu, real vv, real ww) { return uu^2 + vv^2 + ww^2; }\n"
                 "define quantity quant1 energy modulus .1 method facet_scalar_integral global "
                 "scalar_integrand: fn1(x,y)*z\n"
                 "define quantity quant2 energy modulus .1 method edge_scalar_integral global "
                 "scalar_integrand: fn1(y,z)+x\n"
                 "define constraint 77 formula: fn2(x,y,z) = 5\n"
                 "set vertex constraint 77 where id == 1\n")
        if inline:
            for call, formula in names.items():
                extra = extra.replace(call, formula)
        show = ('foreach vertex vv do printf "@@ST v%d %.15g %.15g %.15g\\n",vv.id,vv.x,vv.y,vv.z\n'
                'printf "@@ST total %.15g\\n",total_energy\n')
        r = written_model(exe, model, extra + script + show, args=list(args))
        out += r.out
        yield f"survives {'formulas' if inline else 'functions'}", r.ended, r.why()
        yield f"no errors with {'formulas' if inline else 'functions'}", "ERROR" not in r.out, r.why()
        states.append([v for l in r.out.splitlines() if "@@ST" in l
                       for v in map(float, l.split("@@ST", 1)[1].split()[1:])])
    yield "enough results", len(states[0]) > 20, str(len(states[0]))
    yield ("same results as the formulas", *close(states[0], states[1], 1e-9))
    return Run(0, out)


FUNCTION_SCRIPTS = {"forces": "r\nm\n.01\ng 5\n", "hessian": "r\nm\n.01\ng 5\nhessian\n"}


def indexed_coordinate_case(exe):
    """x[1] in a formula was a component of the edge vector in an edge integral, and had no
    derivatives, so it did not work in a constraint."""
    names = {"x*x*y+z": "scalar", "x[1]*x[1]*x[2]+x[3]": "scalar"}
    text = "constraint 1\nformula: x[1]^2+x[2]^2+x[3]^2 = 1\n"
    for i, formula in enumerate(names, 1):
        text += f"quantity quant{i} info_only method edge_scalar_integral\nscalar_integrand: {formula}\n"
    for i, parts in enumerate((("x*y", "z", "x^2"), ("x[1]*x[2]", "x[3]", "x[1]^2")), 3):
        text += (f"quantity quant{i} info_only method edge_vector_integral\nvector_integrand:\n"
                 + "".join(f"q{k}: {p}\n" for k, p in enumerate(parts, 1)))
    text += ("vertices\n1 .8 .7 .5 constraint 1\n2 2 1 1 fixed\nedges\n1 1 2 quant1 quant2 quant3 quant4\n")
    r = written_model(exe, text, "".join(
        f'printf "@@ST quant{i} %.17g\\n",quant{i}.value\n' for i in range(1, 5))
        + 'g 3\nprintf "@@ST radius %.17g\\n",vertex[1].x^2+vertex[1].y^2+vertex[1].z^2\n')
    yield "survives the calculation", r.ended, r.why()
    yield ("same scalar integral as with x, y and z", *close(r.state("quant2"), r.state("quant1"), 1e-14))
    yield ("same vector integral as with x, y and z", *close(r.state("quant4"), r.state("quant3"), 1e-14))
    yield ("constraint is met", *close(r.state("radius"), [1.0], 1e-12))
    return r


def surface_case(exe, text, script, wanted):
    """Edits or pops a surface, then checks it with surfaces.Surface. wanted is what to compare:
    vertices, edges, facets, bodies, euler, size, volume, popped (in all), quads (popped by
    pop_quad_to_quad), the highest valence, and in the string model the most edges at a vertex
    (spokes)."""
    wanted = dict(wanted or {})
    r = written_model(exe, text, script + "\n" + mark("CHECK") + "C\n" + mark("CHECKED")
                      + surfaces.LISTING)
    yield "survives the commands", r.ended, r.why()
    allowed = wanted.pop("message", ())
    allowed = (allowed,) if isinstance(allowed, str) else allowed
    floor = wanted.pop("floor", False)
    messages = re.findall(r"(?:ERROR|WARNING) \d+[^\n]*|syntax error", r.out)
    messages = [m for m in messages if not any(a in m for a in allowed)]
    yield "no errors", not messages, "; ".join(messages[:3])
    for a in allowed:
        yield "says so", a in r.out, a
    walls = wanted.pop("walls", None)
    if walls:
        yield "right walls", r.state("walls") == walls, f"{r.state('walls')} instead of {walls}"
    checked = r.between("CHECK", "CHECKED")
    yield "C is clean", "Checks completed" in checked and "WARNING" not in checked, checked[-300:]
    s = surfaces.Surface(r.out, floor)
    yield "consistent", not s.faults, "; ".join(s.faults[:4])
    found = {"vertices": len(s.points), "edges": len(s.edges), "facets": len(s.facets),
             "bodies": len(s.volumes), "euler": s.euler, "size": s.size, "volume": s.volume,
             "valence": max(s.valence.values(), default=0), "spokes": max(s.spokes.values(), default=0),
             "popped": sum(map(int, re.findall(r"popped: (\d+)", r.out))),
             "quads": sum(map(int, re.findall(r"pop_quad_to_quad count: (\d+)", r.out)))}
    for name, value in wanted.items():
        yield (f"right {name}", abs(found[name] - value) <= 1e-9,
               f"{found[name]:.12g} instead of {value:.12g}")
    return r


TOTALS = ('printf "@@ST {0} %.17g %d %d %d %d\\n",total_area,vertex_count,edge_count,facet_count,'
          'body_count\nforeach body bb do printf "@@{0}B %d %.17g\\n",bb.id,bb.volume\n')


def lagrange_refine_case(exe, model, setup, string=False):
    """Refining in the Lagrange model divides each polynomial patch into four of the same
    degree (each edge into two, for strings), so the surface does not change: area and every
    volume stay as they were."""
    script = (setup + "recalc\n" + TOTALS.format("BEFORE") + "r\nrecalc\n" + TOTALS.format("AFTER")
              + mark("CHECK") + "C\n" + mark("CHECKED"))
    r = (written_model(exe, model, script) if isinstance(model, str)
         else evolver(exe, model, script))
    yield "survives", r.ended, r.why()
    messages = re.findall(r"(?:ERROR|WARNING) \d+[^\n]*", r.out)
    yield "no errors", not messages, "; ".join(messages[:3])
    checked = r.between("CHECK", "CHECKED")
    yield "C is clean", "Checks completed" in checked and "WARNING" not in checked, checked[-300:]
    before, after = r.state("BEFORE"), r.state("AFTER")
    if not (before and after):
        yield "totals", False, "not printed"
        return r
    yield "same area", *close([after[0]], [before[0]], 1e-11 * before[0])
    volumes = [dict(re.findall(rf"@@{tag}B (\d+) (\S+)", r.out)) for tag in ("BEFORE", "AFTER")]
    worst = max((abs(float(volumes[1][b]) - float(v)) for b, v in volumes[0].items()), default=0)
    yield "same volumes", worst <= 1e-11, f"a volume changed by {worst:.3g}"
    if string:
        yield "two edges for one", after[2] == 2 * before[2], f"{before[2]:g} -> {after[2]:g}"
    else:
        yield "four facets for one", after[3] == 4 * before[3], f"{before[3]:g} -> {after[3]:g}"
    return r


def torus_case(exe, script, wanted=None, model="twointor.fe", cell=1.0):
    """Edits of twointor.fe, two cells filling a unit torus, or of symtest.fe, the same cells
    in the general symmetry-group code, whose volumes are not computed (cell None). Checked
    without the wraps Evolver stores: every facet must close, adding its edges as vectors (ee.x, ee.y, ee.z include the
    wrap), the facet areas from those vectors must add up to the total area, and
    V - E + F - B must stay 0, as for any foam filling a torus."""
    listing = ('recalc\nforeach facet ff do { printf "@@TF"; foreach ff.edge ee do '
               'printf " %.17g %.17g %.17g",ee.x,ee.y,ee.z; printf "\\n" }\n'
               + TOTALS.format("AFTER") + 'printf "@@ST volume %.17g\\n",sum(body,volume)\n')
    r = evolver(exe, SAMPLES / model,
                script + "\n" + mark("CHECK") + "C\n" + mark("CHECKED") + listing)
    yield "survives", r.ended, r.why()
    messages = re.findall(r"(?:ERROR|WARNING) \d+[^\n]*", r.out)
    yield "no errors", not messages, "; ".join(messages[:3])
    checked = r.between("CHECK", "CHECKED")
    yield "C is clean", "Checks completed" in checked and "WARNING" not in checked, checked[-300:]
    facets = [[float(x) for x in row.split()] for row in re.findall(r"@@TF (.*)", r.out)]
    totals = r.state("AFTER")
    if not facets or not totals:
        yield "listed", False, "no facets"
        return r
    open_facets, area = 0, 0.0
    for row in facets:
        sides = [row[k:k + 3] for k in range(0, len(row), 3)]
        open_facets += max(abs(sum(s[k] for s in sides)) for k in range(3)) > 1e-9
        u, w = sides[0], [-x for x in sides[-1]]
        n = (u[1] * w[2] - u[2] * w[1], u[2] * w[0] - u[0] * w[2], u[0] * w[1] - u[1] * w[0])
        area += math.sqrt(sum(x * x for x in n)) / 2
    yield "facets close", not open_facets, f"{open_facets} facets do not close"
    yield "areas add up", *close([area], [totals[0]], 1e-9)
    euler = totals[1] - totals[2] + totals[3] - totals[4]
    yield "V-E+F-B is 0", euler == 0, f"{euler:g}"
    if cell is not None:
        yield "fills the torus", *close(r.state("volume"), [cell], 1e-9)
    for name, value in (wanted or {}).items():
        found = {"facets": totals[3], "edges": totals[2], "bodies": totals[4],
                 "quads": sum(map(int, re.findall(r"pop_quad_to_quad count: (\d+)", r.out)))}[name]
        yield f"right {name}", found == value, f"{found:g} instead of {value:g}"
    return r

def surface_cases():
    """(name, datafile, commands, wanted) for surface_case()."""
    # Popping a vertex where many films meet leaves a foam with at most three films on an edge.
    for name, solid, volume in (
            ("tetrahedron", surfaces.TETRAHEDRON, 8 / 3), ("cube", surfaces.CUBE, 8),
            ("octahedron", surfaces.OCTAHEDRON, 4 / 3),
            ("prism3", surfaces.prism(3), 2 * 3 * math.sqrt(3) / 4),
            ("prism3_tall", surfaces.prism(3, 2), 4 * 3 * math.sqrt(3) / 4),
            ("prism5", surfaces.prism(5, .8), 1.6 * 2.5 * math.sin(2 * math.pi / 5)),
            ("prism6", surfaces.prism(6), 2 * 3 * math.sin(math.pi / 3))):
        kept = {"euler": 1, "volume": volume, "bodies": len(solid[1]), "valence": 3}
        text, hub = surfaces.cone(solid), len(solid[0]) + 1
        if name == "tetrahedron":
            kept.update(popped=0, vertices=5)
        yield f"pop_{name}", text, "o", kept
        if name == "octahedron":  # four films on each spoke, which only o pops
            kept = dict(kept, valence=4)
        yield f"pop_{name}_vertex", text, f"pop vertex[{hub}]", kept
    text, kept = surfaces.cone(surfaces.prism(3)), {"euler": 1, "volume": 3 * math.sqrt(3) / 2}
    inside = "edge ee where ee.valence==3 and sum(ee.vertex,fixed)==0"
    film = "facet ff where sum(ff.vertex,fixed)==0"
    as_edge = dict(kept, vertices=11, edges=31, facets=26)
    as_face = dict(kept, vertices=12, edges=36, facets=30)
    to_edge, to_face = "pop_to_edge on\no\n", "pop_to_face on\no\n"
    yield "pop_to_edge", text, to_edge, as_edge
    yield "pop_to_face", text, to_face, as_face
    yield "pop_edge_to_tri", text, to_edge + f"pop_edge_to_tri {inside}", as_face
    yield "pop_tri_to_edge", text, to_face + f"pop_tri_to_edge {film}", as_edge
    yield ("pop_edge_and_back", text,
           to_edge + f"pop_edge_to_tri {inside}\npop_tri_to_edge {film}", as_edge)
    cube = surfaces.cone(surfaces.CUBE)
    for name, before in (("", "o\n"), ("_refined", "o\ng 5\nr\n")):
        yield (f"pop_quad_to_quad{name}", cube, before + f"pop_quad_to_quad {film}",
               {"euler": 1, "volume": 8, "valence": 3})
    # The quad left by o, in other shapes and orientations: longer one way, so the pairs of
    # sides are taken the other way round; facets and edges turned over, so the corners are
    # met from the other side; the films beside it in more pieces; and in the quadratic model.
    box = surfaces.cone(([(1.4 * x, y, z) for x, y, z in surfaces.CUBE[0]], surfaces.CUBE[1]))
    films = "refine edge ee where ee.valence==2 and sum(ee.vertex,fixed)<=1\n"
    for name, text, volume, before in (
            ("long", box, 11.2, "o\n"),
            ("turned", cube, 8, "o\nreverse_orientation facet where id%2==0\n"
                                "reverse_orientation edge where id%3==0\n"),
            ("turned_all", box, 11.2, "o\nreverse_orientation facet\nreverse_orientation edge\n"),
            ("split_films", box, 11.2, "o\n" + films),
            ("split_films_turned", cube, 8, "o\n" + films + "reverse_orientation facet where id%2==0\n"),
            ("quadratic", box, 11.2, "quadratic\no\n")):
        back = "linear\n" if "quadratic" in before else ""
        yield (f"pop_quad_to_quad_{name}", text, before + f"pop_quad_to_quad {film}\n" + back,
               {"euler": 1, "volume": volume, "valence": 3, "quads": 1})
    # The quad itself in more facets. Split three times, deleting its edges stops short around
    # a vertex of many edges; building the new quad then broke the surface, and now it stops
    # with the old one collapsed.
    inner = "refine edge ee where ee.valence==2 and sum(ee.vertex,fixed)==0\n"
    for k in (1, 2, 3):
        wanted = {"euler": 1, "volume": 8, "quads": int(k < 3)}
        if k == 3:
            wanted["message"] = ("WARNING 1903", "WARNING 6127")
        yield (f"pop_quad_to_quad_split_{k}", cube, "o\n" + inner * k + f"pop_quad_to_quad {film}",
               wanted)
    for n in (4, 5, 6, 7):
        kept = {"euler": 1, "volume": n * math.sin(2 * math.pi / n), "bodies": n, "valence": 3}
        yield f"pop_edge_{n}", surfaces.book(n), "O", dict(kept, popped=n - 3)
        yield f"pop_edge_{n}_refined", surfaces.book(n), "r\nO\no\ng 5", kept

    # Films that end on walls.
    at = surfaces.on_sphere
    floor = "constraint 1\nformula: z = 0\n"
    corner = floor + "constraint 2\nformula: x = 0\nconstraint 3\nformula: y = 0\n"
    feet = [(at(a), [1]) for a in (0, 90, 180, 270)]
    tops = [(at(45, .7), []), (at(225, .7), [])]
    yield ("wall_two_edges",
           surfaces.wall_cone(feet + tops, [(5, 1), (5, 2), (6, 3), (6, 4), (5, 6)], floor, [1]),
           "pop vertex[7]", {"popped": 1, "vertices": 8, "edges": 13, "facets": 6})
    yield ("wall_three_edges", surfaces.wall_cone(
        [(at(a), [1]) for a in (0, 120, 240)] + [(at(a, .7), []) for a in (0, 120, 240)],
        [(4, 1), (5, 2), (6, 3), (4, 5), (5, 6), (6, 4)], floor, [1]),
        "pop vertex[7]", {"popped": 1, "vertices": 8, "edges": 16, "facets": 9})
    yield ("wall_two_films",
           surfaces.wall_cone(feet + tops, [(1, 5), (5, 2), (3, 6), (6, 4)], floor, [1]),
           "pop vertex[7]", {"popped": 1, "euler": 2})
    # Two triple lines whose feet point nearly opposite ways pull apart with a twisted facet
    # between them; two films touching at a point whose angles add to more than a half turn
    # pull out a triangle, unless pop_disjoin is on.
    def two_tops(angles, arcs):
        return surfaces.wall_cone([(at(a), [1]) for a in angles[:4]]
                                  + [(at(a, .7), []) for a in angles[4:]], arcs, floor, [1])
    spokes = [(5, 1), (5, 2), (6, 3), (6, 4), (5, 6)]
    pinch = [(1, 5), (5, 2), (3, 6), (6, 4)]
    for name, angles, arcs, how, wanted in (
            ("wall_two_edges_twist", (0, 160, 180, 340, 80, 260), spokes, "",
             {"vertices": 9, "edges": 18, "facets": 10}),
            ("wall_two_edges_twist_turned", (160, 0, 340, 180, 80, 260), spokes, "",
             {"vertices": 9, "edges": 18, "facets": 10}),
            ("wall_two_films_triangle", (0, 120, 180, 300, 60, 240), pinch, "",
             {"vertices": 9, "edges": 16, "facets": 8, "euler": 1}),
            ("wall_two_films_triangle_turned", (120, 0, 300, 180, 60, 240), pinch, "",
             {"vertices": 9, "edges": 16, "facets": 8, "euler": 1}),
            ("wall_two_films_disjoin", (0, 120, 180, 300, 60, 240), pinch, "pop_disjoin on\n",
             {"vertices": 8, "edges": 10, "facets": 4, "euler": 2})):
        yield name, two_tops(angles, arcs), how + "pop vertex[7]", dict(wanted, popped=1)
    # The same with each film closed into a body: the triangle gets a septum between them.
    for name, feet, tops, wanted in (("triangle", (0, 120, 180, 300), (60, 240), {"facets": 11}),
                                     ("open", (0, 90, 180, 270), (45, 225), {"facets": 6})):
        yield (f"wall_two_bodies_{name}",
               surfaces.capped_films([at(a) for a in feet], [at(a, .7) for a in tops]),
               "pop vertex[7]", dict(wanted, popped=1, bodies=2, floor=True))
    # It comes off the wall that the triple line is less perpendicular to.
    for name, height, counts in (("low", .6, (7, 11, 5)), ("high", .8, (6, 9, 4))):
        yield (f"wall_two_walls_{name}", surfaces.wall_cone(
            [(at(20), [1]), (at(-60), [1]), (at(90, .5), [2]), (at(0, height), [])],
            [(4, 1), (4, 2), (4, 3)], corner, [1, 2]),
            "pop vertex[5]",
            {"popped": 1, **dict(zip(("vertices", "edges", "facets"), counts))})
    # In a corner the vertex only comes off a wall that no edge is on.
    middle = (at(45, .6), [])
    walls = 'printf "@@ST walls %d %d %d\\n",' + ",".join(
        f"count(vertex where id==5 and on_constraint {i},1)" for i in (1, 2, 3))
    yield ("corner_three_walls", surfaces.wall_cone(
        [(at(45), [1]), ((0, .6, .8), [2]), ((.6, 0, .8), [3]), middle],
        [(4, 1), (4, 2), (4, 3)], corner, [1, 2, 3]),
        "pop vertex[5]\n" + walls, {"popped": 0, "walls": [1, 1, 1]})
    yield ("corner_two_walls", surfaces.wall_cone(
        [(at(45), [1]), ((0, .6, .8), [2]), (at(20, .3), []), middle],
        [(4, 1), (4, 2), (4, 3)], corner, [1, 2, 3]),
        "pop vertex[5]\n" + walls, {"popped": 1, "walls": [1, 1, 0]})

    # Two cones tip to tip come apart, or join in a neck.
    for z in (.3, .9):
        rings = [(at(a, s * z), []) for s in (1, -1) for a in range(0, 360, 60)]
        arcs = [(s + k, s + (k + 1) % 6) for s in (1, 7) for k in range(6)]
        text = surfaces.wall_cone(rings, arcs)
        for name, how, euler, valence in (("disjoin", "pop_disjoin on", 2, 2),
                                          ("enjoin", "septum_flag off\npop_enjoin on", 0, 2),
                                          ("septum", "septum_flag on\npop_enjoin on", 1, 3)):
            yield (f"neck_{name}_{'narrow' if z > .5 else 'wide'}", text,
                   how + "\npop vertex[13]", {"popped": 1, "euler": euler, "valence": valence})

    # Merging facets, whichever way they are turned.
    for bodies in ((True, True), (True, False), (False, False)):
        for flip in (False, True):
            for turn in range(3):
                text, wanted = surfaces.prism_pair(flip, turn, bodies)
                for f, g in ((1, 9), (9, 1)):
                    yield (f"facet_merge/{sum(bodies)}_bodies_{'flipped_' if flip else ''}"
                           f"{turn}_{f}_{g}", text, f"facet_merge({f},{g})",
                           {"vertices": 9, "edges": 21, "facets": 15, "size": wanted[f][0],
                            "volume": wanted[f][1]})
            # Vertices the facets already share have to be matched with themselves.
            for shared in ("4,10", "5,11"), ("4,10",):
                text, wanted = surfaces.prism_pair(flip, 1, bodies)
                yield (f"facet_merge/{sum(bodies)}_bodies_{'flipped_' if flip else ''}"
                       f"{len(shared)}_shared", text,
                       "".join(f"vertex_merge({v})\n" for v in shared) + "facet_merge(1,9)",
                       {"vertices": 9, "edges": 21, "facets": 15, "size": wanted[1][0],
                        "volume": wanted[1][1]})
    text = surfaces.prism_pair()[0]
    yield "vertex_merge", text, "vertex_merge(4,10)", {"vertices": 11, "edges": 24, "facets": 16}
    yield "edge_merge", text, "edge_merge(1,22)", {"vertices": 10, "edges": 23, "facets": 16}

    # Editing a foam and a closed film. These change the size only where noted.
    same = {"size": 24 + 12 * math.sqrt(2), "volume": 8, "euler": 1}
    bend = "set vertex x x+.03*sin(id*7) where not fixed\nset vertex y y+.03*sin(id*5) where not fixed\n"
    for name, script, wanted in (
            ("refine", "r\nr", same), ("long_edges", "r\nl\n.5", same),
            ("skinny", "r\nK\n.9", same), ("notch", "r\nn\n.5", same),
            ("refine_edges", "refine edge", same), ("refine_facets", "refine facet", same),
            ("equiangulate", "r\nu", {"volume": 8, "euler": 1}),
            ("average", "r\nV", {"volume": 8, "euler": 1}),
            ("swap", "r\nedgeswap edge where id%5==0", {"volume": 8, "euler": 1}),
            ("delete_edges", "r\nr\ndelete edge where id%7==0", {"volume": 8, "euler": 1}),
            ("delete_facets", "r\nr\ndelete facet where id%11==0", {"volume": 8, "euler": 1}),
            ("reverse", "reverse_orientation facet where id%2==0\n"
                        "reverse_orientation edge where id%2==0\nr", same),
            ("rebody", "r\nrebody", dict(same, bodies=6)),
            ("dissolve_body", "dissolve body[1]\nr", {"bodies": 5}),
            ("mixed", "r\nr\n" + bend + "K\n.6\nt\n.12\nw\n.004\nu\nV\nl\n.3",
             {"volume": 8, "euler": 1})):
        yield f"edit_{name}", cube, script, wanted
    # star_finagling read past the end of its list of edges.
    closed = (SAMPLES / "cube.fe").read_text(encoding="latin-1").partition("\nread")[0] + "\n"
    for i, (size, small) in enumerate(((.35, .03), (.3, .02), (.45, .01)), 1):
        yield (f"edit_star_finagling_{i}", closed,
               "r\nset vertex x x+.05*sin(9*id)\nn\n.3\nstar_finagling on\n"
               f"t\n{size}\nw\n{small}", {"euler": 1, "bodies": 1})

    # Strings. A vertex with n spokes pops into n-2 with three.
    for n in (3, 4, 5, 6, 8):
        kept = {"euler": 1, "volume": n / 2 * math.sin(2 * math.pi / n), "bodies": n, "spokes": 3}
        text = surfaces.wheel(n)
        yield f"string_pop_{n}", text, "o", dict(kept, popped=n - 3, edges=3 * (n - 1))
        yield f"string_pop_{n}_vertex", text, f"pop vertex[{n + 1}]\ng 10\nr\ng 5", kept
    kept = {"euler": 1, "volume": 2, "bodies": 4, "spokes": 3, "edges": 9}
    inner = "edge ee where sum(ee.vertex,fixed)==0"
    yield "string_t1", surfaces.wheel(4), f"o\nt1_edgeswap {inner}", kept
    yield "string_t1_twice", surfaces.wheel(4), f"o\nt1_edgeswap {inner}\nt1_edgeswap {inner}", kept
    text, area = surfaces.wheel(5), 2.5 * math.sin(2 * math.pi / 5)
    same = {"euler": 1, "volume": area, "bodies": 5}
    for name, script, wanted in (
            ("refine", "r\nr", dict(same, size=5 + 10 * math.sin(math.pi / 5), edges=40)),
            ("long_edges", "l\n.4", dict(same, size=5 + 10 * math.sin(math.pi / 5))),
            ("delete_edges", "r\nr\ndelete edge where id%4==0", same),
            ("average", "r\n" + bend + "V", same),
            ("reverse", "reverse_orientation edge where id%2==0\n"
                        "reverse_orientation facet where id%2==0\nr", dict(same, edges=20)),
            ("dissolve_edge", "dissolve edge[1]",
             dict(same, facets=4, edges=9, message="WARNING 2172")),
            ("dissolve_facet", "dissolve facet[1]", {"facets": 4, "volume": .8 * area}),
            ("delete_facet", "delete facet[2]", dict(same, facets=3))):
        yield f"string_{name}", text, script, wanted

    # Popping where films meet in ways the cases above miss. Four triple points round a vertex
    # with cells of two and four sides: the ODD4CONE pop.
    for name, shape in (("", (.5, 45)), ("_wide", (.3, 80)), ("_narrow", (.8, 20))):
        text = surfaces.cone(surfaces.odd4(*shape))
        kept = {"popped": 1, "euler": 1, "valence": 3, "facets": 32, "bodies": 4}
        yield f"pop_odd4{name}", text, "o", kept
        yield f"pop_odd4{name}_vertex", text, "pop vertex[9]", kept
    # Two films meeting on a wall: at more than 120 degrees the line splits in two (two_split),
    # at less it stays. Either way the area stays 4/sin(angle/2). The retries of O ran away and
    # overran two_split's lists; two_split joined its halves wrongly; and a fixed line was
    # refined without end.
    for angle, n, popped in ((40, 4, 0), (100, 4, 4), (100, 12, 12), (140, 12, 12)):
        text = surfaces.two_films(angle, n)
        wanted = {"popped": popped, "edges": 7 * n + 2 + popped, "facets": 4 * n,
                  "size": 4 / math.sin(math.radians(angle / 2)), "valence": 2}
        for how in ("o", "O"):
            yield f"wall_split_{angle}_{n}_{how}", text, how, wanted
    yield ("wall_split_fixed", surfaces.two_films(40, inner="fixed"), "O",
           {"popped": 0, "edges": 30, "size": 4 / math.sin(math.radians(20))})

    # A string vertex on a wall, with and without facets; with none, popping it read a facet
    # that is not there. Two strings far apart on the wall come apart there; close together they
    # join first. Angles are not symmetric about the normal, where the choice is a tie that
    # rounding decides.
    for name, angles, popped, edges, spokes in (
            ("two", (40, 135), 1, 2, 1), ("two_same_side", (60, 80), 1, 3, 3),
            ("three", (30, 90, 150), 2, 4, 3), ("four", (20, 70, 110, 160), 3, 6, 3)):
        for cells, bodies, more in ((False, False, ""), (True, False, "_cells"),
                                    (True, True, "_bodies")):
            if len(angles) == 2 and cells and not bodies:
                continue
            chords = len(angles) - 1 if cells else 0
            yield (f"string_wall_{name}{more}", surfaces.string_wall(angles, cells, bodies), "o",
                   {"popped": popped, "spokes": max(spokes, 1 + bool(chords)),
                    "facets": chords, "edges": edges + chords})
    yield ("string_dissolve_free_edge", surfaces.string_wall((45, 135)),
           "dissolve edge[1]\ndissolve vertex", {"vertices": 2, "edges": 1})

    # Other edits of strings. rebody gave the old facet to the new body, left an empty facet
    # behind, and made lists of facets that do not close.
    pair = surfaces.string_pair()
    yield ("string_vertex_merge", pair, "vertex_merge(2,5)\nvertex_merge(3,8)\nedge_merge(2,8)",
           {"vertices": 6, "edges": 7, "facets": 2, "volume": 2, "euler": 1, "spokes": 3})
    hexagon = surfaces.string_polygon(6)
    yield ("string_vertex_merge_pinch", hexagon, "vertex_merge(1,4)",
           {"vertices": 5, "edges": 6, "facets": 2, "bodies": 1})
    yield ("string_vertex_merge_pinch_bare", surfaces.string_polygon(6, body=False),
           "vertex_merge(1,4)", {"vertices": 5, "edges": 6, "facets": 2})
    yield ("string_rebody", surfaces.wheel_shared_body(), "rebody",
           {"bodies": 4, "facets": 4, "volume": 2, "euler": 1})
    # facet_crosscut, in all its kinds of facet. A cut from a vertex off a closed facet made a
    # facet that never closes.
    cut = "ne := facet_crosscut(1,1,3)"
    square = 2.0
    circle = "space_dimension 2\nstring\nconstraint 1\nformula: x^2+y^2 = 1\n"
    for name, text, script, wanted in (
            ("", pair, cut, {"edges": 9, "facets": 3, "volume": 2}),
            ("_fixed", surfaces.string_polygon(4, "fixed"), cut, {"edges": 5, "volume": square}),
            ("_constraint", surfaces.string_polygon(4, "constraint 1", head=circle), cut,
             {"edges": 5, "facets": 2, "volume": square}),
            ("_quadratic", pair, f"quadratic\n{cut}\nlinear", {"edges": 9, "facets": 3, "volume": 2}),
            ("_hexagon_quadratic", hexagon, "quadratic\nne := facet_crosscut(1,1,4)\nlinear",
             {"edges": 7, "facets": 2, "volume": 1.5 * math.sqrt(3)}),
            ("_bare", surfaces.string_polygon(5, body=False), "ne := facet_crosscut(1,2,4)",
             {"edges": 6, "facets": 2}),
            ("_off_facet", pair, "ne := facet_crosscut(1,1,7)",
             {"message": "ERROR 5679", "edges": 8, "facets": 2})):
        yield f"string_crosscut{name}", text, script, wanted

    # Edits in the quadratic and Lagrange models, back in the linear one for the check. Films
    # did not pop right in the Lagrange model and now refuse to.
    cube = surfaces.cone(surfaces.CUBE)
    same = {"volume": 8, "euler": 1, "bodies": 6}
    for model, back in (("quadratic", "linear"), ("lagrange 2", "lagrange 1"),
                        ("lagrange 3", "lagrange 1"), ("bezier_basis on\nlagrange 2", "lagrange 1")):
        tag = model.replace("bezier_basis on\n", "bezier_").replace(" ", "")
        for name, script in (("refine", "r\nr"), ("swap", "r\nedgeswap edge where id%5==0")):
            yield f"{tag}_{name}", cube, f"{model}\n{script}\n{back}", same
        if model == "quadratic":
            for name, script, more in (("delete", "r\ndelete edge where id%7==0", {}),
                                       ("delete_fixed", "delete edge where fixed", {"edges": 44}),
                                       ("long", "l\n.5", {}), ("pop", "o", {"popped": 1})):
                yield f"{tag}_{name}", cube, f"{model}\n{script}\n{back}", dict(same, **more)
        else:
            for name, script in (("o", "o"), ("O", "O"), ("pop_vertex", "pop vertex[9]"),
                                 ("pop_edge", "pop edge[1]")):
                yield (f"{tag}_refuses_{name}", cube, f"{model}\n{script}\n{back}",
                       dict(same, message="ERROR 2855", edges=44))
            yield (f"string_{tag}_pop", surfaces.wheel(5), f"{model}\no\n{back}",
                   {"popped": 2, "bodies": 5, "euler": 1, "spokes": 3})


def histogram_case(exe, letter, bins):
    """Commands that ask for a limit show a histogram on h. An answer that is no number read
    outside an array."""
    r = evolver(exe, SAMPLES / "cube.fe", f"r\n{mark('ASK')}{letter}\nh\nq\n{mark('ASKED')}"
                + 'printf "@@ST count %d\\n",edge_count\n')
    yield "survives an answer that is no number", r.ended, r.why()
    counts = [int(n) for n in re.findall(r"^\s*[\d.]+ -\s+[\d.]+\s+(\d+)\s*$",
                                         r.between("ASK", "ASKED"), re.M)]
    yield "right histogram", counts == bins, f"{counts} instead of {bins}"
    yield "no change", r.state("count") == [144.0], f"{r.state('count')} edges"
    return r


def recovery_cases():
    for name, setup, command, single in TRAPPED:
        yield f"recovery/{name}", lambda exe, a=(name, setup, command, single): trapped_case(exe, *a)
    yield "recovery/sample_slidestr", lambda exe: sample_case(
        exe, "slidestr.fe", "g 5\nr\ng 5\n", 2577)
    yield "recovery/sample_simplex3", lambda exe: sample_case(
        exe, "simplex3.fe", "g 5\nr\ng 5\n", 1454)
    yield "recovery/repeated_failure", repeated_failure_case
    yield "recovery/hessian_menu_subshell", subshell_case
    yield "recovery/hessian_menu_undo", menu_undo_case
    yield "recovery/long_jiggle_normal", long_jiggle_case
    for name, script in SQUARE_GRAD.items():
        yield f"recovery/square_grad_{name}", lambda exe, a=(name, script): square_grad_case(exe, *a)
    yield "recovery/square_grad_value", square_grad_value_case
    yield "recovery/square_grad_boundary", square_grad_boundary_case
    for name, args in SQUARE_GRAD_STEPS.items():
        yield (f"recovery/square_grad_steps_{name}",
               lambda exe, a=args: square_grad_steps_case(exe, *a))
    yield "recovery/square_grad_error", square_grad_error_case
    yield "recovery/square_grad_runge_kutta", square_grad_runge_kutta_case
    for name, args in APPROX_SAMPLES.items():
        yield (f"recovery/approx_curvature_{name}",
               lambda exe, a=args: approx_curvature_case(exe, *a))
    yield "recovery/approx_curvature_boundary", approx_curvature_boundary_case
    yield "recovery/approx_curvature_simplex", approx_curvature_simplex_case
    for name, setup in STRING_FACET_MODELS.items():
        yield f"recovery/string_facet_{name}", lambda exe, s=setup: string_facet_case(exe, s)
    yield "recovery/string_facet_load", string_facet_load_case
    yield "recovery/string_torus", string_torus_case
    yield "recovery/sample_crystal", crystal_case
    yield "recovery/stress_integral", stress_integral_case
    for method in ("true_writhe", "writhe", "twist"):
        yield f"recovery/plane_{method}", lambda exe, m=method: writhe_case(exe, m)
    for model, (setup, methods) in LINEAR_ONLY.items():
        for method in methods.split():
            yield (f"recovery/linear_only_{method}",
                   lambda exe, a=(model, setup, method): linear_only_case(exe, *a))
    yield ("recovery/linear_only_threads", lambda exe: linear_only_case(
        exe, "quantity_string.fe", "", "writhe", args=("-p4",)))
    for method, error in (("writhe", "ERROR 6102"), ("hooke_energy", "ERROR 1766")):
        yield (f"recovery/linear_only_energy_{method}",
               lambda exe, a=(method, error): linear_only_energy_case(exe, *a))
    for method in ANY_MODEL:
        yield f"recovery/any_model_{method}", lambda exe, m=method: any_model_case(exe, m)
    for model, (total, methods) in CONVERTED.items():
        for method in methods.split():
            for suffix, args in (("", ()), ("_threads", ("-p4",))):
                yield (f"recovery/converted_{method}{suffix}",
                       lambda exe, a=(model, total, method, args): converted_case(exe, *a))
    yield "recovery/attribute_errors", attribute_errors_case
    for name, definition in BAD_DEFINITIONS.items():
        yield (f"recovery/bad_definition_{name}",
               lambda exe, d=definition: bad_definition_case(exe, d))
    yield "recovery/bad_definition_forward", bad_forward_case
    for name, args in BAD_LIMITS.items():
        yield f"recovery/bad_{name}", lambda exe, a=args: bad_limit_case(exe, *a)
    for kind, args in (("constraint", BAD_LIMITS["constraint_name"]),):
        yield (f"recovery/bad_{kind}_numbered",
               lambda exe, a=args: bad_limit_case(exe, *a, name="3"))
    for kind in ("constraint", "boundary"):
        for suffix, convert in (("", ""), ("_converted", "convert_to_quantities\n")):
            yield (f"recovery/redefined_{kind}{suffix}",
                   lambda exe, a=(kind, convert): redefined_energy_case(exe, *a))
    for model in CONTENT:
        for kind in ("constraint", "boundary"):
            for start in ("loaded", "loaded_converted", "defined", "converted"):
                yield (f"recovery/content_{model}_{kind}_{start}",
                       lambda exe, a=(model, kind, start): content_case(exe, *a))
    for suffix, args in (("", ()), ("_threads", ("-p4",))):
        yield (f"recovery/instance_modulus{suffix}",
               lambda exe, a=args: instance_modulus_case(exe, a))
    for space, model in (("string", "string\n"), ("film", "")):
        for name, setup in (("linear", ""), ("quadratic", "quadratic\n"),
                            ("lagrange", "lagrange 3\n"),
                            ("converted", "convert_to_quantities\n")):
            yield (f"recovery/metric_length_{space}_{name}",
                   lambda exe, a=(model, setup): metric_length_case(exe, *a))
        yield (f"recovery/metric_length_{space}_threads",
               lambda exe, m=model: metric_length_case(exe, m, "", ("-p4",)))
        for name, method in (("alone", ""), ("length", "metric_edge_length"),
                             ("area", "metric_facet_area")):
            if (space, name) != ("string", "area"):
                yield (f"recovery/metric_totals_{space}_{name}",
                       lambda exe, a=(model, method): metric_totals_case(exe, *a))
    yield "recovery/metric_area_four_dims", metric_four_dims_case
    for name, metric in (("klein", "klein_metric"), ("none", "")):
        yield (f"recovery/metric_length_{name}",
               lambda exe, m=metric: metric_error_case(exe, m))
    for name, setup, args in (("linear", "", ()), ("quadratic", "quadratic\n", ()),
                              ("threads", "", ("-p4",))):
        yield (f"recovery/edge_tension_{name}",
               lambda exe, a=(setup, args): edge_tension_case(exe, *a))
    for name, text in TENSION_HESSIANS.items():
        yield (f"recovery/tension_hessian_{name}",
               lambda exe, t=text: tension_hessian_case(exe, t))
    full = "metric\n" + "".join(" ".join("2+x^2" if i == j else "0.1*y" for j in range(4)) + "\n"
                                for i in range(4))
    for name, args in {
            "conformal": ("conformal_metric 1+x^2\n",),
            "conformal_threads": ("conformal_metric 1+x^2\n", SIMPLEX_PAIR, 3, ("-p3",)),
            "full": (full,),
            "klein": ("klein_metric\n", SIMPLEX_FOLD, 2)}.items():
        yield (f"recovery/simplex_metric_{name}",
               lambda exe, a=args: simplex_metric_case(exe, *a))
    yield "recovery/simplex_metric_klein_refused", simplex_klein_refused_case
    for method in NOT_SIMPLEX:
        for name, edges in (("bare", False), ("edges", True)):
            yield (f"recovery/simplex_refused/{method}_{name}",
                   lambda exe, a=(method, edges): simplex_not_simplex_case(exe, *a))
    for method in ("sq_mean_curvature", "sq_mean_curv_cyl", "curvature_binormal"):
        yield (f"recovery/simplex_refused/{method}_lagrange",
               lambda exe, m=method: simplex_not_simplex_case(exe, m, True, "lagrange 2\n"))
    yield "recovery/simplex_methods_kept", simplex_methods_kept_case
    for method in ("facet_knot_energy", "facet_knot_energy_fix", "bi_surface"):
        for name, a in {"closed": (), "branched": (), "apart": (), "solids": (),
                        "solids_threads": (("-p3",),)}.items():
            yield (f"recovery/simplex_forces/{method}_{name}",
                   lambda exe, a=(method, name.split("_")[0], *a): simplex_pairs_forces_case(exe, *a))
    yield "recovery/simplex_area_share", simplex_area_share_case
    for name, args in {"serial": (), "threads": ("-p3",)}.items():
        yield (f"recovery/simplex_adjacent_pairs_{name}",
               lambda exe, a=args: simplex_adjacent_pairs_case(exe, a))
    for name, a in {"first": (INERTIA + SPRING,), "last": (SPRING + INERTIA,),
                    "threads": (SPRING + INERTIA, "", ("-p3",))}.items():
        yield f"recovery/inertia/spring_{name}", lambda exe, a=a: inertia_spring_case(exe, *a)
    yield "recovery/inertia/mass", inertia_mass_case
    yield "recovery/inertia/pendulum", inertia_pendulum_case
    for name, a in {"plain": (), "converted": ("convert_to_quantities\n",),
                    "threads": ("", ("-p3",))}.items():
        yield f"recovery/inertia/bubble_{name}", lambda exe, a=a: inertia_bubble_case(exe, *a)
    yield "recovery/inertia/restored", inertia_restored_case
    yield "recovery/runge_kutta/step", runge_kutta_step_case
    for name, a in RK_MOTIONS.items():
        yield f"recovery/runge_kutta/{name}", lambda exe, a=a: runge_kutta_order_case(exe, *a)
    yield "recovery/runge_kutta/restored", runge_kutta_restored_case
    yield "recovery/bouzidi_refused", bouzidi_refused_case
    for name, args in (("builtin", ()), ("builtin_q", ("-q",))):
        yield (f"recovery/simplex_square_curvature_{name}",
               lambda exe, a=args: simplex_square_curvature_case(exe, a))
    for name, header in SIMPLEX_WRAPS.items():
        yield (f"recovery/simplex_wraps_{name}",
               lambda exe, h=header: simplex_wraps_case(exe, h))
    yield "recovery/simplex_wraps_threads", lambda exe: simplex_wraps_case(
        exe, SIMPLEX_WRAPS["torus"], ("-p3",))
    yield "recovery/simplex_edges", simplex_edges_case
    yield "recovery/simplex_edges_lagrange", simplex_edges_lagrange_case
    for space in K_VECTOR_MODELS:
        for name, a in {"linear": ("",), "threads": ("", ("-p3",)),
                        "quadratic": ("quadratic\n",), "lagrange": ("lagrange 3\n",)}.items():
            yield (f"recovery/edge_k_vector_{space}_{name}",
                   lambda exe, a=(space, *a): edge_k_vector_case(exe, *a))
    for name, a in {"linear": ("",), "threads": ("", ("-p3",)),
                    "lagrange": ("lagrange 2\n",)}.items():
        yield (f"recovery/edge_k_vector_simplex_{name}",
               lambda exe, a=a: simplex_edge_k_vector_case(exe, *a))
    for method in ("edge_k_vector_integral", "simplex_k_vector_integral"):
        for order in (0, 1, 2):
            yield (f"recovery/k_vector_order_{method.split('_')[0]}_{order}",
                   lambda exe, a=(method, order): k_vector_order_case(exe, *a))
    for name, a in {"raised": ("lagrange 2\n", 3), "from_one": ("lagrange 1\n", 3),
                    "lowered": ("lagrange 4\n", 2),
                    "threads": ("lagrange 2\n", 4, ("-p3",))}.items():
        yield f"recovery/simplex_order_{name}", lambda exe, a=a: simplex_order_case(exe, *a)
    for order in (2, 3):
        yield (f"recovery/simplex_normal_{order}",
               lambda exe, n=order: simplex_normal_case(exe, n))
    for name, a in {"linear": ("simplex_representation\n", "quadratic\n"),
                    "lagrange": ("simplex_representation\n", "lagrange 2\nquadratic\n"),
                    "datafile": ("simplex_representation\nquadratic\n", ""),
                    "datafile_first": ("quadratic\nsimplex_representation\n", "")}.items():
        yield (f"recovery/simplex_quadratic_{name}",
               lambda exe, a=a: simplex_quadratic_refused_case(exe, *a))
    for name, a in {"2": ("lagrange 2\n", 9, 5), "3": ("lagrange 3\n", 25, 12),
                    "raised": ("lagrange 2\nlagrange 3\n", 25, 12),
                    "edge": ("lagrange 2\n", 10, 6, "edges\n1 1 2 5\n")}.items():
        yield f"recovery/simplex_fixed_{name}", lambda exe, a=a: simplex_fixed_case(exe, *a)
    for order in (2, 3):
        yield (f"recovery/simplex_constraint_{order}",
               lambda exe, n=order: simplex_constraint_case(exe, n))
    yield ("recovery/torus_wires/ddd_gamma_sq",
           lambda exe: torus_pairs_case(exe, "ddd_gamma_sq", "edge", "closed"))
    for shape, kinds in TORUS_PAIRS.items():
        for kind, methods in kinds.items():
            for a in ((m, kind, shape) for m in methods.split()):
                yield (f"recovery/torus_pairs/{a[0]}_{shape}",
                       lambda exe, a=a: torus_pairs_case(exe, *a))
    for setup in ("quadratic", "lagrange 3", "lagrange 4", "r", "r 2"):
        for shape in ("closed", "closed_surface"):
            yield (f"recovery/torus_pairs/knot_energy_{shape}_{setup.replace(' ', '_')}",
                   lambda exe, a=(shape, setup + "\n"):
                       torus_pairs_case(exe, "knot_energy", "vertex", *a))
    yield "recovery/torus_pairs/around", torus_around_case
    for curve in KNOT_CURVES:
        yield (f"recovery/knot_forces_uniform_{curve}",
               lambda exe, c=curve: knot_forces_case(exe, "uniform_knot_energy", c))
    for name, a in {"cubed": (3,), "threads": (2, ("-p3",))}.items():
        yield (f"recovery/knot_forces_uniform_{name}",
               lambda exe, a=a: knot_forces_case(exe, "uniform_knot_energy", "closed", *a))
    yield "recovery/knot_circle", knot_circle_case
    for method in ("knot_thickness_0", "knot_thickness_p", "knot_thickness_p2"):
        for curve in KNOT_CURVES:
            yield (f"recovery/knot_forces_{method[5:]}_{curve}",
                   lambda exe, a=(method, curve): knot_forces_case(exe, *a))
    yield "recovery/plane_curvature/string_effective_area", plane_string_effective_area_case
    yield "recovery/levine/forces", levine_forces_case
    yield "recovery/levine/sphere", levine_sphere_case
    yield "recovery/levine/space_4d", levine_space_case
    for toggle in ("effective_area", "normal_curvature"):
        for how in ("keyword", "command"):
            yield (f"recovery/curvature_toggle/{toggle}_{how}",
                   lambda exe, a=(toggle, how): curvature_toggle_case(exe, *a))
    for form in PLANE_CURVATURE:
        yield (f"recovery/plane_curvature/{form}",
               lambda exe, form=form: plane_curvature_case(exe, form))
        for way in PLANE_NORMAL_NEEDS:
            yield (f"recovery/plane_curvature/{form}_{way}",
                   lambda exe, a=(form, way): plane_curvature_refused_case(exe, *a))
    for dim in (3, 4):
        yield (f"recovery/circular_arc/circle_{dim}d",
               lambda exe, dim=dim: circular_arc_circle_case(exe, dim))
        yield (f"recovery/circular_arc/forces_{dim}d",
               lambda exe, dim=dim: circular_arc_forces_case(exe, dim))
    yield "recovery/circular_arc/circle_2d", lambda exe: circular_arc_circle_case(exe, 2)
    yield "recovery/circular_arc/forces_2d", lambda exe: circular_arc_forces_case(exe, 2)
    yield "recovery/circular_arc/turned", circular_arc_turned_case
    for curve in KNOT_CURVES:
        yield (f"recovery/knot_pairs_value_{curve}",
               lambda exe, curve=curve: knot_pairs_value_case(exe, curve))
    for name, a in {"closed": ("closed",), "link": ("link",), "open": ("open",),
                    "branched": ("branched",), "cubed": ("closed", 3), "fourth": ("closed", 4),
                    "threads": ("closed", 2, ("-p3",))}.items():
        yield (f"recovery/knot_forces_proj_{name}",
               lambda exe, a=a: knot_forces_case(exe, "proj_knot_energy", *a))
    yield "recovery/proj_knot_value", lambda exe: proj_knot_value_case(exe, KNOT_POINTS, 3)
    for power in (2, 4):
        yield (f"recovery/knot_forces_proj_aimed_{power}",
               lambda exe, p=power: knot_forces_case(exe, "proj_knot_energy", "closed", p, (),
                                                     KNOT_AIMED))
    yield ("recovery/knot_forces_proj_aimed_3",
           lambda exe: knot_forces_case(exe, "proj_knot_energy", "closed", 3, (), KNOT_AIMED))
    yield "recovery/proj_knot_value_aimed", lambda exe: proj_knot_value_case(exe, KNOT_AIMED, 3)
    for name, a in {"closed": (), "sheet": (), "branched": (), "apart": (4,),
                    "closed_threads": (3, ("-p3",))}.items():
        yield (f"recovery/surface_forces_facet_knot_{name}",
               lambda exe, a=(name.split("_")[0], *a): surface_forces_case(
                   exe, "facet_knot_energy", *a))
    yield "recovery/facet_knot_value", facet_knot_value_case
    for name, a in {"closed": (), "sheet": (), "branched": (), "apart": (4,),
                    "closed_threads": (3, ("-p3",))}.items():
        yield (f"recovery/surface_forces_knot_fix_{name}",
               lambda exe, a=(name.split("_")[0], *a): surface_forces_case(
                   exe, "facet_knot_energy_fix", *a))
    yield "recovery/facet_knot_fix", facet_knot_fix_case
    for name, a in {"closed": (), "sheet": (), "branched": (), "apart": (4,),
                    "closed_threads": (3, ("-p3",))}.items():
        yield (f"recovery/surface_forces_bi_surface_{name}",
               lambda exe, a=(name.split("_")[0], *a): surface_forces_case(
                   exe, "bi_surface", *a))
    yield "recovery/bi_surface_areas", bi_surface_area_case
    # curvature energies
    sq, eff, normal = (NAMED.format(m + "sq_mean_curvature") for m in ("", "eff_area_", "normal_"))
    each = "define vertex attribute h_zero real\n"
    own = {v: f" h_zero {0.2*v - 0.5:.2f}" for v in range(1, 5)}
    two_fixed = {2: " fixed", 3: " fixed"}
    two_on = {2: " constraint 1", 3: " constraint 1"}
    two_boundary = {2: "0.1 boundary 1", 3: "1.3 boundary 1"}
    cases = {
        "eff_closed": (eff, "closed"), "eff_sheet": (eff, "sheet"), "eff_disk": (eff,),
        "normal_closed": (normal, "closed"), "normal_disk": (normal,),
        "plain_sheet": (sq, "sheet"),
        "h_zero_closed": (H_ZERO + sq, "closed"), "h_zero_sheet": (H_ZERO + sq, "sheet"),
        "h_zero_branched": (H_ZERO + sq, "branched"), "h_zero_normal": (H_ZERO + normal,),
        "threads": (eff, "disk", None, "", ("-p3",)),
        **{f"built_in_{k}_{s}": (b, s) for k, b in BUILT_IN.items() for s in ("closed", "disk")},
        **{f"built_in_h_zero_{s}": (H_ZERO + BUILT_IN["plain"], s) for s in ("sheet", "branched")},
        "own_h_zero": (each + sq, "closed", own), "own_h_zero_normal": (each + normal, "closed", own),
        "own_h_zero_built_in": (each + BUILT_IN["normal"], "closed", own),
        **{f"shared_area_{k}": ("boundary_curvature\n" + m, "disk", two_fixed)
           for k, m in {"plain": sq, "eff": eff, "normal": normal, "h_zero": H_ZERO + sq,
                        **{f"built_in_{k}": b for k, b in BUILT_IN.items()}}.items()},
        **{f"boundary_{k}": (HELIX + m, "disk", two_boundary)
           for k, m in {"plain": sq, "eff": eff, "normal": normal, "h_zero": H_ZERO + sq,
                        "built_in": BUILT_IN["eff_area"]}.items()},
        "integral_normal": ("normal_curvature\n" + BUILT_IN["integral"],),
        "integral_normal_h_zero": (H_ZERO + "normal_curvature\n" + BUILT_IN["integral"],),
        "plane_built_in_h_zero": (H_ZERO + PLANE + BUILT_IN["plain"], "disk", two_on),
        **{f"ellipsoid_{k}": (ELLIPSOID + m, "disk", two_on)
           for k, m in {"plain": sq, "eff": eff, "normal": normal, "h_zero": H_ZERO + sq,
                        **{f"built_in_{k}": b for k, b in BUILT_IN.items()}}.items()},
        **{f"self_similar_{k}": (*a, "self_similar on\nself_sim_coeff := 0.7\n")
           for k, a in {"closed": (sq, "closed", None), "disk": (sq, "disk", None),
                        "built_in": (BUILT_IN["plain"], "disk", None),
                        "ellipsoid": (ELLIPSOID + sq, "disk", two_on)}.items()},
    }
    for name, a in cases.items():
        yield (f"recovery/curvature_forces_{name}",
               lambda exe, a=a: curvature_forces_case(exe, *a))
    for name, head in {"plain": sq, "eff": eff, "normal": normal}.items():
        yield (f"recovery/curvature_forces_loose_{name}",
               lambda exe, head=head: curvature_forces_case(exe, head, loose=True))
    for name, head in {"": "", "_h_zero": H_ZERO}.items():
        yield (f"recovery/curvature_forces_flat{name}", lambda exe, head=head:
               curvature_forces_case(exe, head + BUILT_IN["integral"], flat=True))
    yield "recovery/curvature_h_zero_value", curvature_h_zero_value_case
    yield "recovery/simplex_converted", simplex_converted_case
    yield "recovery/simplex_converted_threads", lambda exe: simplex_converted_case(exe, ("-p3",))
    for metric in ("klein", "conformal"):
        for rep, head in (("film", ""), ("string", "string\nspace_dimension 3\n")):
            text = head + EDGE_METRICS[metric] + METRIC_EDGES
            models = {"linear": ("",), "threads": ("", ("-p3",))}
            if metric == "conformal":
                models.update(quadratic=("quadratic\n",), lagrange=("lagrange 3\n",))
            for name, a in models.items():
                yield (f"recovery/length_totals_{metric}_{rep}_{name}",
                       lambda exe, a=(text, *a): length_totals_case(exe, *a))
    for metric, text in EDGE_METRICS.items():
        for rep, head in (("film", ""), ("string", "string\nspace_dimension 3\n")):
            for how, setup in (("plain", ""), ("converted", "convert_to_quantities\n")):
                yield (f"recovery/metric_tension_{metric}_{rep}_{how}",
                       lambda exe, a=(head + text, setup): metric_tension_case(exe, *a))
    for name, args in {
            "flat": ("quantity_cube.fe", ""),
            "lagrange": ("quantity_cube.fe", "lagrange 3\n"),
            "metric": ("metric_loop.fe", "r\n"),
            "metric_quadratic": ("metric_loop.fe", "quadratic\n")}.items():
        yield (f"recovery/edge_tension_energy_{name}",
               lambda exe, a=args: edge_tension_energy_case(exe, *a))
    for name, args in DENSITY_CHANGES.items():
        yield f"recovery/density_{name}", lambda exe, a=args: density_change_case(exe, *a)
    for name, setup in (("linear", ""), ("quadratic", "quadratic\n"),
                        ("converted", "convert_to_quantities\n")):
        yield f"recovery/film_gravity_{name}", lambda exe, a=setup: film_gravity_case(exe, a)
    yield "recovery/twist_straight", twist_case
    yield "recovery/plane_sq_torsion", sq_torsion_plane_case
    for name in ("drop", "sheet"):
        yield (f"recovery/plane_quadratic_{name}",
               lambda exe, f=f"plane_{name}.fe": plane_quadratic_case(exe, f))
    for name in ("wire", "torus"):
        yield (f"recovery/sq_torsion_{name}",
               lambda exe, f=f"torsion_{name}.fe": sq_torsion_case(exe, f))
    for name, setup in FULL_GRAVITY_MODELS.items():
        yield f"recovery/full_gravity_{name}", lambda exe, s=setup: full_gravity_case(exe, s)
    for name, args in STABILITY.items():
        yield f"recovery/stability_{name}", lambda exe, a=args: stability_single_case(exe, *a)
    yield "recovery/stability_same_surface", stability_same_surface_case
    yield "recovery/stability_none_free", stability_none_free_case
    for name, args in SQUARE_GRAD_CONVERGES.items():
        yield (f"recovery/square_grad_converges_{name}",
               lambda exe, a=args: square_grad_converges_case(exe, *a))
    yield "recovery/delete_facet", delete_facet_case
    for name, setup in (("linear", ""), ("quadratic", "quadratic\n")):
        yield f"recovery/facet_crosscut_{name}", lambda exe, a=setup: facet_crosscut_case(exe, a)
    for order in ("big", "little"):
        yield f"recovery/binary_printf_{order}", lambda exe, a=order: binary_printf_case(exe, a)
    for where in ("datafile", "command"):
        yield (f"recovery/attribute_formula_{where}",
               lambda exe, a=where: attribute_formula_case(exe, a))
    yield "recovery/attribute_bad_formula", attribute_bad_formula_case
    for case in (command_text_case, long_macro_case, long_transform_expr_case,
                 nested_file_error_case, bad_phase_file_case):
        yield f"recovery/{case.__name__.removesuffix('_case')}", case
    for length in (190, 210, 1010, 2010, 20000):
        for how in ("prompt", "file"):
            yield (f"recovery/long_line_{length}_{how}",
                   lambda exe, a=(length, how): long_line_case(exe, *a))
    yield "recovery/long_history", long_history_case
    yield "recovery/simplex_delete", simplex_delete_case
    yield "recovery/simplex_delete_shortest", simplex_delete_shortest_case
    for name, setup, sweeps in (("cube", "r\nr\nr\n", 2),
                                ("turned", "r\nr\nr\nshow_trans \"rrruuu\"\n", 2),
                                ("flat", "r\nr\nr\nset vertex x .5\n", 0)):
        yield (f"recovery/painter_sweeps_{name}",
               lambda exe, a=(setup, sweeps): painter_sweeps_case(exe, *a))
    for kind in ("copy", "scaled", "sum", "difference", "product", "dot"):
        for seed in (1, 2, 3):
            yield (f"recovery/array_{kind}_{seed}",
                   lambda exe, a=(kind, seed): array_expressions_case(exe, *a))
    yield "recovery/array_mismatch", array_mismatch_case
    for name, factors, value in (("whole", "ru*ru", 14), ("rows", "rv[1]*rw[2]", 68),
                                 ("integer", "iv[1]*rw[2]", 68), ("mixed", "ru*iv[2]", 32)):
        yield (f"recovery/array_dot_energy_{name}",
               lambda exe, a=(factors, value): array_dot_energy_case(exe, *a))
    for group in (*formulas.FORMULAS, *formulas.COMMAND_GROUPS):
        yield f"recovery/derivatives_{group}", lambda exe, g=group: derivatives_case(exe, g)
    yield "recovery/derivatives_function", function_formula_case
    for name in quantity_methods.CASES:
        yield f"recovery/method_{name}", lambda exe, n=name: quantity_method_case(exe, n)
    for shape in quantity_methods.EIGEN:
        for model in quantity_methods.EIGEN_MODELS:
            yield (f"recovery/linear_metric_{shape}_{model}",
                   lambda exe, a=(shape, model): linear_metric_case(exe, *a))
    for mix in (0, 0.5, 1):
        yield f"recovery/eigen_commands_mix{mix}", lambda exe, m=mix: eigen_commands_case(exe, m)
    yield "recovery/hessian_menu_eigen", hessian_menu_eigen_case
    yield "recovery/hessian_menu_chebychev", hessian_menu_chebychev_case
    yield "recovery/hessian_menu_choices", hessian_menu_choices_case
    yield "recovery/linear_metric_dump", linear_metric_dump_case
    for name, a in (("plain", (False, None)), ("metric", (True, None)), ("capped", (False, 0.01))):
        yield f"recovery/saddle_{name}", lambda exe, a=a: saddle_case(exe, *a)
    for two in (False, True):
        for how in ("hessian", "menu", "seek"):
            yield (f"recovery/optparam_{'two' if two else 'one'}_{how}",
                   lambda exe, a=(two, how): optparam_hessian_case(exe, *a))
    yield "recovery/optparam_restore", optparam_restore_case
    for name, a in (("dirichlet", ("dirichlet", 3, 1.0008459621108, 2e-6)),
                    ("dirichlet_seek", ("dirichlet_seek", 3, 1.0047, 5e-6)),
                    ("sobolev", ("sobolev", 40, 1.196, 2e-3)),
                    ("sobolev_seek", ("sobolev_seek", 40, 1.119, 1e-4))):
        yield f"recovery/area_{name}", lambda exe, a=a: area_steps_case(exe, *a)
    # In dirichlet_mode, hessian must take the dirichlet command's step: 1.00084596211072.
    for mode, first in (("dirichlet_mode", 1.0008459621108), ("sobolev_mode", 1.0025)):
        yield (f"recovery/area_hessian_{mode}",
               lambda exe, a=(mode, first): area_steps_case(exe, "hessian", 3, a[1], 2e-6, a[0]))
    yield "recovery/area_mode_toggle", area_mode_toggle_case
    for model in ("string", "quadratic", "lagrange 2"):
        for command, code in (("dirichlet", 6128), ("sobolev", 6129), ("dirichlet_seek", 6128),
                              ("sobolev_seek", 6129)):
            yield (f"recovery/area_refused_{model.replace(' ', '')}_{command}",
                   lambda exe, a=(model, command, code): area_refused_case(exe, *a))
    for name, ceiling in (("floor", None), ("squeezed", 0.7)):
        yield f"recovery/one_sided_{name}", lambda exe, c=ceiling: one_sided_case(exe, c)
    yield "recovery/h_inverse_metric_step", h_inverse_metric_step_case
    for name, axes in (("ellipse", (1.5, 0.7)), ("circle", (1, 1))):
        yield f"recovery/h_inverse_metric_{name}", lambda exe, a=axes: h_inverse_metric_flow_case(exe, *a)
    yield "recovery/h_inverse_metric_surface", h_inverse_metric_surface_case
    for group in commands.GROUPS:
        yield f"recovery/command_print_{group}", lambda exe, g=group: command_print_case(exe, g)
    for group in commands.GROUPS:
        yield f"recovery/command_run_{group}", lambda exe, g=group: command_run_case(exe, g)
    yield "recovery/command_values", command_values_case
    yield "recovery/string_edge_bodies", string_edge_bodies_case
    yield "recovery/constraint_global", constraint_global_case
    for table in ("internal_variables", "togglenames"):
        yield f"recovery/read_{table}", lambda exe, tb=table: read_names_case(exe, tb)
    yield "recovery/dump_commands", dump_commands_case
    for name, (model, setup, dim) in STORAGE_MODELS.items():
        yield f"recovery/storage_order_{name}", lambda exe, a=(model, setup, dim): storage_order_case(exe, *a)
    yield "recovery/storage_order_unkeyed", storage_order_unkeyed_case
    for name, (model, mode, dim) in DETORUS.items():
        yield f"recovery/detorus_{name}", lambda exe, a=(model, mode, dim): detorus_case(exe, *a)
    for model in ("string", "soapfilm"):
        yield f"recovery/content_wall_{model}", lambda exe, m=model: content_wall_case(exe, m)
    for name, (model, mode, copies) in EXPORTS.items():
        yield f"recovery/export_{name}", lambda exe, a=(model, mode, copies): export_case(exe, *a)
    yield "recovery/export_string", export_string_case
    yield "recovery/export_short_name", export_short_name_case
    yield "recovery/export_end_of_input", export_end_of_input_case
    yield "recovery/help_entries", help_entries_case
    for name in datafiles.BROKEN:
        yield f"recovery/datafile_{name}", lambda exe, n=name: broken_datafile_case(exe, n)
    for name in DUMPS:
        yield f"recovery/dump_reload_{name}", lambda exe, n=name: dump_reload_case(exe, n)
    yield "recovery/unset_attribute", unset_attribute_case
    for group in quantity_methods.SYMMETRY:
        yield f"recovery/symmetry_{group}", lambda exe, g=group: symmetry_case(exe, g)
    yield "recovery/symmetry_limits", symmetry_limits_case
    for name in SIMPLEX_MODIFY:
        yield f"recovery/simplex_{name}", lambda exe, n=name: simplex_modify_case(exe, n)
    yield "recovery/simplex_facet_normal", simplex_facet_normal_case
    yield "recovery/simplex_edge_energy", simplex_edge_energy_case
    yield "recovery/moving_values", moving_values_case
    yield "recovery/diffusion", diffusion_case
    yield "recovery/boundary_declarations", boundary_declarations_case
    yield "recovery/refine_boundary", refine_boundary_case
    yield "recovery/delete_edge_refusals", delete_edge_refusals_case
    yield "recovery/pop_disjoin", pop_disjoin_case
    for ranks in ((1, 2), (2, 1)):
        yield (f"recovery/content_rank_{ranks[0]}{ranks[1]}",
               lambda exe, rk=ranks: content_rank_case(exe, rk))
    for model in ("string", "soapfilm"):
        yield (f"recovery/laplacian_mean_curvature_{model}",
               lambda exe, m=model: laplacian_mean_curvature_case(exe, m))
    for name in COMPONENT_COUNTS:
        yield f"recovery/component_counts_{name}", lambda exe, n=name: component_counts_case(exe, n)
    for name in CHECK_REPORTS:
        yield f"recovery/check_{name}", lambda exe, n=name: check_reports_case(exe, n)
    yield "recovery/check_original_names", check_original_names_case
    for name in MOTIONS:
        yield f"recovery/motion_{name}", lambda exe, n=name: motion_case(exe, n)
    for order in (2, 3, 4):
        yield f"recovery/lagrange_average_{order}", lambda exe, o=order: lagrange_average_case(exe, o)
    for name, script in (("gradient", "m 0.01\ng 3\n"), ("hessian", "hessian\n")):
        yield (f"recovery/derivatives_boundary_parameter_{name}",
               lambda exe, s=script: boundary_parameter_case(exe, s))
    for i, (formula, python) in enumerate(formulas.COMPOUND):
        for sparse in (True, False):
            yield (f"recovery/compound_{i}_{'sparse' if sparse else 'dense'}",
                   lambda exe, a=(formula, python, sparse): compound_case(exe, *a))
    for name, a in NOT_DIFFERENTIABLE.items():
        yield (f"recovery/derivatives_refused_{name}",
               lambda exe, a=a: function_refused_case(exe, *a))
    for name, script in FUNCTION_SCRIPTS.items():
        yield (f"recovery/derivatives_integrals_{name}",
               lambda exe, s=script: function_integrals_case(exe, s))
    for name, a in ENDLESS.items():
        yield f"recovery/endless_{name}", lambda exe, a=a: endless_case(exe, *a)
    yield "recovery/attribute_error", attribute_error_case
    yield "recovery/indexed_coordinate", indexed_coordinate_case
    for name, *args in surface_cases():
        yield f"recovery/surface/{name}", lambda exe, a=args: surface_case(exe, *a)
    # Lagrange refining is exact, in all orders, with either basis, in a torus too.
    cube = surfaces.cone(surfaces.CUBE)
    turned = "reverse_orientation edge where id%2==0\nreverse_orientation facet where id%3==0\n"
    for name, model, before in (("cube", cube, ""), ("cube_turned", cube, turned),
                                ("torus", SAMPLES / "twointor.fe", ""),
                                ("string", surfaces.wheel(5), "")):
        for order in ("lagrange 2", "lagrange 3", "lagrange 4", "bezier_basis on\nlagrange 2",
                      "bezier_basis on\nlagrange 3"):
            tag = order.replace("bezier_basis on\n", "bezier_").replace(" ", "")
            yield (f"recovery/refine_exact/{name}_{tag}",
                   lambda exe, a=(model, before + order + "\n", name == "string"):
                   lagrange_refine_case(exe, *a))
    # Edits in a torus, where edges wrap.
    for name, script, wanted in (
            ("refine", "r", {"facets": 288}), ("delete_edges", "r\nr\ndelete edge where id%7==0", {}),
            ("tiny_edges", "r\nr\nt\n.05", {}), ("swap", "r\nedgeswap edge where id%5==0", {}),
            ("pop", "r\nset vertex x x+.01*sin(5*id)\no", {}),
            ("quadratic_delete", "quadratic\nr\ndelete edge where id%7==0\nlinear", {}),
            ("quadratic_refine", "quadratic\nr\nlinear", {"facets": 288}),
            ("lagrange_refine", "lagrange 3\nr\nlagrange 1", {"facets": 288}),
            ("bezier_refine", "bezier_basis on\nlagrange 2\nr\nlagrange 1", {"facets": 288}),
            ("pop_quad_to_quad", "r\no\npop_quad_to_quad facet", {})):
        yield f"recovery/torus/{name}", lambda exe, a=(script, wanted): torus_case(exe, *a)
        if name in ("refine", "delete_edges", "tiny_edges", "quadratic_delete", "pop"):
            yield (f"recovery/torus/symmetry_group_{name}",
                   lambda exe, a=(script, wanted, "symtest.fe", None): torus_case(exe, *a))
    # tordup (y) doubles the cell along a period. In 16 cells the square faces of the Kelvin
    # cells have triple lines with ends of their own, so pop_quad_to_quad can turn them.
    for name, script, cell, wanted in (
            ("tordup", "y 1", 2, {"bodies": 4, "facets": 144}),
            ("tordup_all", "y 1\ny 2\ny 3", 8, {"bodies": 16, "facets": 576}),
            ("tordup_pop_quad_to_quad", "y 1\ny 2\ny 3\npop_quad_to_quad facet", 8, {"quads": 47})):
        yield (f"recovery/torus/{name}",
               lambda exe, a=(script, wanted, "twointor.fe", cell): torus_case(exe, *a))
    for letter, bins in {"l": [96, 48], "t": [96, 48], "w": [96], "K": [96], "n": [120, 24]}.items():
        yield (f"recovery/histogram_{letter}",
               lambda exe, a=(letter, bins): histogram_case(exe, *a))
    for name, script in CONTEXTS.items():
        yield f"recovery/context_{name}", lambda exe, s=script: context_case(exe, s)


# File names and keywords too long for evolver's buffers must be refused, not overflow them.
LONG_NAMES = {  # name: keyword arguments for evolver(), with LONG standing for the name
    "command_line": dict(script="trap_cube.fe\n", args=["LONG"]),
    "command_file": dict(script="", args=["-fLONG"]),
    "read": dict(script='read "LONG"\n'),
    "load": dict(script='load "LONG"\ntrap_cube.fe\n'),
    "addload": dict(script='addload "LONG"\n'),
    "replace_load": dict(script='replace_load "LONG"\ntrap_cube.fe\n'),
    "include": dict(script="", prepend='#include "LONG"\n'),
    "wulff": dict(script="", prepend='wulff "LONG"\n'),
    "colorfile": dict(script='colorfile := "LONG"\n'),
    "help": dict(script='help "LONG"\n'),
    "evolverpath": dict(script='read "nosuch"\n', path="/LONG:/tmp"),
}


def long_name_case(exe, kwargs):
    # About the size of the lexer, path and message buffers: 200, 1000 and 2000.
    out, bad = "", []
    for length in (200, 990, 1100, 2500):
        fill = lambda v: ([fill(x) for x in v] if isinstance(v, list)
                          else v.replace("LONG", "a" * length))
        r = evolver(exe, FIXTURES / "trap_cube.fe", **{k: fill(v) for k, v in kwargs.items()})
        out += r.out
        if not r.ended:
            bad.append(f"length {length}: {r.why()}")
    yield "survives", not bad, "; ".join(bad)
    return Run(0, out)


def path_search_case(exe):
    """An unusable EVOLVERPATH entry must not stop the search of later ones."""
    with tempfile.TemporaryDirectory() as d:
        (Path(d) / "found.cmd").write_text(mark("FOUND"))
        r = evolver(exe, FIXTURES / "trap_cube.fe", 'read "found.cmd"\n',
                    path="/" + "a" * 1100 + ":" + d)
    yield "found", "@@FOUND\n" in r.out, "the file was not found"
    return r


def help_case(exe):
    """Look up help the way users do, with doc/ on EVOLVERPATH."""
    r = evolver(exe, FIXTURES / "trap_cube.fe", 'help hessian\nhelp "gravity"\nhelp "nosuchword"\n',
                path=str(ROOT / "doc"))
    yield "survives", r.ended, r.why()
    yield "found", "Possibly related entries" in r.out, "help printed nothing useful"
    return r


def fma_cases():
    """The recovery cases again, all checks, on the build with fused multiply-adds."""
    for cid, case in recovery_cases():
        yield "fma/" + cid.partition("/")[2], case


def cpu_has_fma():
    try:
        return " fma " in f" {Path('/proc/cpuinfo').read_text()} ".replace("\n", " ")
    except OSError:
        return False


def asan_cases():
    """The recovery cases again, for memory errors only (the numbers were already
    judged), and over-long names."""
    def memory_only(case, exe):
        gen = case(exe)
        try:
            while True:
                check, ok, detail = next(gen)
                if check.startswith("survives") or check in ("trap_fired", "error_raised"):
                    yield check, ok, detail
        except StopIteration as stop:
            return stop.value
    for cid, case in recovery_cases():
        yield "asan/" + cid.partition("/")[2], lambda exe, c=case: memory_only(c, exe)
    for name, kwargs in LONG_NAMES.items():
        yield f"asan/long_name_{name}", lambda exe, k=kwargs: long_name_case(exe, k)
    yield "asan/evolverpath_search", path_search_case
    yield "asan/help", help_case


# ---------------------------------------------------------------- threads suite

NUDGE = "foreach vertex vv where not fixed do { vv.x += 1e-12*sin(vv.id); vv.y += 1e-12*cos(vv.id) }\n"

THREAD_OPS = {  # name: (script, tolerance against the serial result)
    "recalc": ("recalc\n", 1e-9),
    "gradient": ("g 5\n", 1e-6),
    "hessian": ("g 5\nhessian\n", 1e-6),
    "square_grad": ("g 5\nsquared_gradient on\ng 3\n", 1e-6),
}


def threads_case(exe, model, op, counts, repeats):
    script, tol = THREAD_OPS[op]
    # 'r' twice so there are enough elements for the workers to share.
    full = "r\nr\n" + script + state("end")
    serial = evolver(exe, model, full)
    err = re.search(r"ERROR \d+.*", serial.out)
    if err or not serial.ended or serial.state("end") is None:
        raise Skip("serial run unusable: " + (err.group(0) if err else serial.why()))
    again = evolver(exe, model, full)
    if diff(serial.state("end"), again.state("end")) > 0:
        yield "serial_repeatable", False, "two serial runs differ"
        return serial
    unstable = None
    if op != "recalc":
        # Far from a minimum a step can amplify rounding error without limit, and
        # threads legitimately sum in another order. Only judge threads on cases
        # where a serial run shrugs off a tiny nudge.
        nudged = evolver(exe, model, "r\nr\n" + NUDGE + script + state("end"))
        d = diff(serial.state("end"), nudged.state("end"))
        if d > tol:
            unstable = f"result not compared: a 1e-12 nudge changes the serial result by {d:.3g}"
    # -p1 uses the threaded code with a single worker: a mismatch there is a
    # plain logic error. Mismatches only at higher counts point to races.
    bad_end, worst = [], {}
    for n in counts:
        for _ in range(repeats):
            r = evolver(exe, model, full, args=[f"-p{n}"], timeout=20)
            if not r.ended:
                bad_end.append(f"-p{n} {r.why()}")
                continue
            group = "one_worker_matches_serial" if n == 1 else "many_workers_match_serial"
            d = diff(serial.state("end"), r.state("end"))
            worst[group] = max(worst.get(group, (0.0, n)), (d, n))
    yield "survives", not bad_end, "; ".join(bad_end)
    if unstable:
        raise Skip(unstable)
    for group, (d, n) in worst.items():
        yield group, d <= tol, f"relative difference {d:.3g} at -p{n} (limit {tol:g})"
    return serial


# Quantity methods, one or more for each way a method shares its work or uses
# neighbouring elements. (datafile, modes) -> method and its integrand.
SCALAR = "scalar_integrand: x^2+y*x+1\n"
VECTOR = "vector_integrand:\nq1: x*y\nq2: y^2+x\nq3: z*x\n"
METHODS = {
    ("quantity_cube.fe", ("value", "gradient")): {
        "vertex_scalar_integral": SCALAR, "edge_length": "", "edge_vector_integral": VECTOR,
        "facet_area": "", "facet_scalar_integral": SCALAR, "facet_vector_integral": VECTOR,
        "gravity_method": "", "full_gravity_method": "", "dihedral_hooke": "", "sq_mean_curvature": "",
        "star_perp_sq_mean_curvature": "", "facet_knot_energy": "",
    },
    ("quantity_string.fe", ("value", "gradient", "hessian")): {
        "vertex_scalar_integral": SCALAR, "edge_length": "", "edge_scalar_integral": SCALAR,
        "edge_vector_integral": VECTOR, "sqcurve_string": "", "knot_energy": "",
    },
}
METHOD_OPS = {
    "value": "",
    "gradient": "m 0\nset probe energy\ng\n",  # scale 0: forces, but no motion
    "hessian": "set probe energy\nhessian\n",
}


def method_case(exe, fixture, method, integrand, op, counts):
    quantity = f"quantity probe info_only method {method} global\n{integrand}"
    # Uneven weights, so that a wrong force or position at any one vertex shows.
    script = METHOD_OPS[op] + ('printf "@@ST end %.17g %.17g %.17g\\n",probe.value,'
                               "sum(vertex,x*(y+2)*(id%7)),"
                               "sum(vertex,(v_force[1]+2*v_force[2]+3*v_force[3])*(id%7))\n"
                               if op == "gradient" else
                               'printf "@@ST end %.17g %.17g\\n",probe.value,'
                               "sum(vertex,x*(y+2)*(id%7))\n")
    serial = evolver(exe, FIXTURES / fixture, script, prepend=quantity)
    err = re.search(r"ERROR:? \d+.*", serial.out)
    if err or serial.state("end") is None:
        yield "serial_usable", False, err.group(0) if err else serial.why()
        return serial
    bad = []
    for n in counts:
        r = evolver(exe, FIXTURES / fixture, script, args=[f"-p{n}"], prepend=quantity, timeout=20)
        ok, d = close(serial.state("end"), r.state("end"), 1e-7)
        if not (ok and r.ended):
            bad.append(f"-p{n} {d if r.ended else r.why()}")
    yield "matches_serial", not bad, "; ".join(bad)
    return serial


def threads_cases(counts, repeats):
    for t in TRAPPED:
        yield (f"threads/trap_{t[0]}",
               lambda exe, a=t: trapped_case(exe, *a, args=[f"-p{max(counts)}"]))
    yield "threads/twist_straight", lambda exe: twist_case(exe, ["-p4"])
    for name in ("drop", "sheet"):
        yield (f"threads/plane_quadratic_{name}",
               lambda exe, f=f"plane_{name}.fe": plane_quadratic_case(exe, f, ["-p4"]))
    yield "threads/sq_torsion", lambda exe: sq_torsion_case(exe, "torsion_torus.fe", ["-p4"])
    yield ("threads/endless_energy",
           lambda exe: endless_case(exe, *ENDLESS["energy"], [f"-p{max(counts)}"]))
    for name, script in FUNCTION_SCRIPTS.items():
        yield (f"threads/function_{name}",
               lambda exe, s=script: function_integrals_case(exe, s, [f"-p{max(counts)}"]))
    for a in (("knot_energy", "vertex", "closed"), ("writhe", "edge", "link"),
              ("facet_knot_energy", "vertex", "apart_surface")):
        yield (f"threads/torus_pairs/{a[0]}",
               lambda exe, a=a: torus_pairs_case(exe, *a, args=["-p4"]))
    yield ("threads/string_facet",
           lambda exe: string_facet_case(exe, "", args=[f"-p{max(counts)}"]))
    for (fixture, ops), methods in METHODS.items():
        for (method, integrand), op in itertools.product(methods.items(), ops):
            kind = fixture[len("quantity_"):-len(".fe")]
            yield (f"threads/method_{kind}_{method}/{op}",
                   lambda exe, a=(fixture, method, integrand, op): method_case(exe, *a, counts))
    for model in sorted(SAMPLES.glob("*.fe")):
        for op in THREAD_OPS:
            yield (f"threads/{model.stem}/{op}",
                   lambda exe, m=model, o=op: threads_case(exe, m, o, counts, repeats))


# ---------------------------------------------------------------- sanitizers

def signatures(text):
    """Stable names (kind and function, no line numbers) for sanitizer reports."""
    found = set()
    for m in re.finditer(r"ERROR: AddressSanitizer: ([\w-]+)(.*?)(?=\n\n|ERROR: Addr|\Z)", text, re.S):
        frame = re.search(r"#\d+ \S+ in (\w+) \S*/(?:src|tests)/", m.group(2)) \
            or re.search(r"#0 \S+ in (\w+)", m.group(2))
        found.add(f"asan:{m.group(1)}:{frame.group(1) if frame else 'unknown'}")
    for m in re.finditer(r"([\w.]+\.[chy]\w*):\d+:\d+: runtime error: (.*)", text):
        what = re.sub(r"0x[0-9a-f]+|-?\d[\d.e+-]*|'[^']*'", "", m.group(2))
        found.add(f"ubsan:{m.group(1)}:{'-'.join(what.split()[:5])}")
    for m in re.finditer(r"SUMMARY: ThreadSanitizer: ([\w -]+?) \S+ in (\w+)", text):
        found.add(f"tsan:{m.group(1).replace(' ', '-')}:{m.group(2)}")
    return found


TSAN_MODELS = [  # model, setup
    ("mound", ""), ("cube", ""), ("cat", ""), ("twointor", ""), ("quad", ""),
    ("quadm", ""), ("knotty", ""), ("column", ""), ("metric", ""), ("slidestr", ""),
    ("cube", "convert_to_quantities"), ("mound", "quadratic"),
]


def tsan_cases():
    for (model, setup), (op, (script, _)) in itertools.product(TSAN_MODELS, THREAD_OPS.items()):
        def case(exe, m=SAMPLES / f"{model}.fe", s=f"{setup}\nr\n{script}"):
            r = evolver(exe, m, s, args=["-p4"], timeout=180)
            yield "survives", r.ended, r.why()
            return r
        yield f"tsan/{model}{'_' + setup if setup else ''}/{op}", case


# ---------------------------------------------------------------- reporting

def execute(job):
    """Run one case; returns (results, sanitizer signatures, skip reason)."""
    cid, case, exe = job
    results, out = [], ""
    gen = case(exe)
    try:
        while True:
            check, ok, detail = next(gen)
            results.append((f"{cid}/{check}", ok, detail))
    except StopIteration as stop:
        out = stop.value.out if stop.value else ""
    except Skip as s:
        return cid, results, set(), str(s)
    return cid, results, signatures(out), None


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("suites", nargs="*", metavar="suite",
                    help="recovery, threads, asan, tsan, fma (default: all)")
    ap.add_argument("-k", metavar="GLOB", help="only run cases matching this pattern")
    ap.add_argument("--src", type=Path, default=ROOT / "src", help="C source tree to build and test")
    ap.add_argument("--binary", type=Path,
                    help="test this executable instead of building (recovery and threads only)")
    ap.add_argument("--build-dir", type=Path, default=HERE / "build")
    ap.add_argument("--threads", default="1,2,4,8", help="-p values to test (default 1,2,4,8)")
    ap.add_argument("--repeats", type=int, default=3, help="runs per -p value (default 3)")
    ap.add_argument("-j", "--jobs", type=int, default=os.cpu_count() or 2)
    ap.add_argument("-v", "--verbose", action="store_true", help="also list passes and skips")
    a = ap.parse_args()

    all_suites = ["recovery", "threads", "asan", "tsan", "fma"]
    suites = a.suites or (all_suites[:2] if a.binary else all_suites)
    for s in suites:
        if s not in all_suites:
            ap.error(f"unknown suite {s!r}")
        if a.binary and s in ("asan", "tsan", "fma"):
            ap.error(f"{s} needs a build, so it cannot be used with --binary")
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))  # crashes are expected; no core files
    counts = [int(n) for n in a.threads.split(",")]

    exes = {}
    def exe(variant):
        if a.binary:
            return a.binary.resolve()
        if variant not in exes:
            print(f"building {variant} ...", flush=True)
            exes[variant] = build(variant, a.src.resolve(), a.build_dir.resolve(), a.jobs)
        return exes[variant]

    serial_jobs, threaded_jobs = [], []
    if "recovery" in suites:
        serial_jobs += [(i, c, exe("plain")) for i, c in recovery_cases()]
    if "asan" in suites:
        serial_jobs += [(i, c, exe("asan")) for i, c in asan_cases()]
    if "fma" in suites:
        if cpu_has_fma():
            serial_jobs += [(i, c, exe("fma")) for i, c in fma_cases()]
        else:
            print("skipping fma: this processor has no fused multiply-add", flush=True)
    if "threads" in suites:
        threaded_jobs += [(i, c, exe("plain")) for i, c in threads_cases(counts, a.repeats)]
    if "tsan" in suites:
        threaded_jobs += [(i, c, exe("tsan")) for i, c in tsan_cases()]
    if a.k:
        serial_jobs = [j for j in serial_jobs if fnmatch.fnmatch(j[0], a.k)]
        threaded_jobs = [j for j in threaded_jobs if fnmatch.fnmatch(j[0], a.k)]
    if not serial_jobs and not threaded_jobs:
        sys.exit("no cases match")

    results, skips, sigs = [], [], {}
    # Threaded cases get fewer slots, so their workers really run at the same time.
    for jobs, slots in ((serial_jobs, a.jobs), (threaded_jobs, max(1, a.jobs // 4))):
        with cf.ThreadPoolExecutor(slots) as ex:
            for cid, res, found, skipped in ex.map(execute, jobs):
                results += res
                if skipped:
                    skips.append((cid, skipped))
                for s in found:
                    sigs.setdefault(s, cid)
    results += [(s, False, f"first seen in {cid}") for s, cid in sorted(sigs.items())]

    known = json.loads((HERE / "known_issues.json").read_text())
    def issue_for(rid):
        return next((k for k in known if any(fnmatch.fnmatchcase(rid, p) for p in k["match"])), None)

    new, fixed, expected, passed = [], [], {}, []
    for rid, ok, detail in results:
        k = issue_for(rid)
        if ok and k and not k.get("intermittent"):
            fixed.append((rid, k["id"]))
        elif ok:
            passed.append(rid)
        elif k:
            expected.setdefault(k["id"], []).append((rid, detail))
        else:
            new.append((rid, detail))

    if a.verbose:
        for rid in passed:
            print(f"PASS   {rid}")
        for cid, why in skips:
            print(f"SKIP   {cid}: {why}")
    for k in known:
        hits = expected.get(k["id"], [])
        if hits:
            print(f"KNOWN  {k['id']}: {k['summary']} ({len(hits)} checks)")
            for rid, detail in hits if a.verbose else hits[:2]:
                print(f"         {rid}: {detail}")
    for rid, kid in fixed:
        print(f"FIXED  {rid} now passes; remove it from '{kid}' in known_issues.json")
    for rid, detail in new:
        print(f"FAIL   {rid}: {detail}")
    print(f"\n{len(passed)} passed, {len(new)} failed, "
          f"{sum(map(len, expected.values()))} known failures, "
          f"{len(fixed)} unexpectedly fixed, {len(skips)} cases skipped")
    return 1 if new or fixed else 0


if __name__ == "__main__":
    sys.exit(main())
