# Regression tests

    python3 tests/run.py                    # everything
    python3 tests/run.py recovery asan      # selected suites
    python3 tests/run.py -k '*/hessian*' -v # selected cases, listing passes and skips

Needs Python 3.9+ and gcc with the sanitizer libraries. Evolver is built without
graphics into `tests/build/`, from the source list in `CMakeLists.txt`; `src/` is never
modified.

| Suite | What it checks |
|---|---|
| `recovery` | Makes a command fail after it has moved vertices, then checks that positions are restored, the reported energy is right, `C` is clean, and later commands work |
| `asan` | Same cases, plus file names too long for the buffers, under AddressSanitizer and UBSan, looking only for crashes and memory errors |
| `threads` | With `-p1,2,4,8` against the serial result: every sample in `fe/`, and a selection of quantity methods. Also the injected errors of `recovery`, raised inside worker threads |
| `tsan` | A selection of samples and models with `-p4` under ThreadSanitizer, looking for data races |
| `fma` | The `recovery` cases again, every check, built with `-march=haswell`, whose fused multiply-adds round differently. It catches results that hold only by exact cancellation. Skipped on a processor without FMA |

`smoke.py` is a short check of a finished executable, which also runs on Windows:
`python3 tests/smoke.py bin/evolver`. GitHub Actions runs it on both systems, and the
suites above on Linux; see `.github/workflows/ci.yml`.

To test other code, use `--src DIR` (another C source tree with the same file
names; also give it its own `--build-dir`) or `--binary FILE` (an existing
executable; `recovery` and `threads` only).

## Reading the results

- `FAIL`: a new problem. Exit status 1.
- `KNOWN`: a failure listed in `known_issues.json`. Does not affect the exit status.
- `FIXED`: a listed failure that now passes. Exit status 1 until you remove its entry,
  so that it cannot come back unnoticed.

`known_issues.json` lists the open faults of `KNOWN_ISSUES.md`. An entry has an `id`, a `summary`, a list `match` of
patterns for check names and, if the check only fails sometimes, `"intermittent": true`.

## How the awkward parts work

- **Injected errors.** `fixtures/trap_cube.fe` has a negligible energy term containing
  `log(wall - dir*z)`. Setting `wall` just past the surface makes the next move fail. If
  the trap does not fire, the case fails instead of passing without testing anything.
- **Unstable cases.** Some steps amplify rounding error enormously, and threads add
  numbers in a different order. If a 1e-12 nudge changes the serial result, the threaded
  result is checked only for crashes, and the case is reported as skipped.
- **Editing and popping.** `surfaces.py` builds small foams, films on walls and string
  networks. After each command it works out areas, volumes and which facets meet from the
  printed vertices, edges and facets alone, and compares them with what Evolver reports. The
  Euler characteristic shows if a command made or closed a hole. The cases cover popping in
  every shape the pop code knows (four triple points round a vertex, two films meeting on a
  wall, string vertices on walls), facet_crosscut, vertex_merge and rebody in the string
  model, and edits in the quadratic and Lagrange models, which go back to the linear model
  before the check. In the string model a facet may be one open chain, as one that ends on a
  wall is; it has no area, and its bodies are not checked.
- **Exact refining and the torus.** Refining in the Lagrange model, of any order and with
  either basis, must leave area and every volume unchanged (`refine_exact/` cases). Edits of
  `twointor.fe` are checked without the stored wraps (`torus/` cases): each facet must close
  when its edges are added as vectors, the areas from those vectors must add up to the total,
  and V - E + F - B must stay 0. The same edits run on `symtest.fe`, the same foam in the
  general symmetry-group code, and on the cell doubled by `tordup` (`y`).
- **Derivatives.** `formulas.py` holds each formula twice, for Evolver and for Python. One `g`
  step gives the forces and one `hessian` step the second derivatives, and both are compared
  with numerical derivatives of the Python version. Groups of formulas also cover values that
  are constants (quantity and method attributes, internal variables, attributes of other,
  fixed elements) and the compiled functions `usr1` and `usr2`. Compound quantities, a formula
  in the values of method instances, are checked in the same way, and an energy with the
  boundary parameter `p1` against the same energy written with coordinates.
- **Quantity methods.** `methods.py` has small surfaces (a curved sheet with a fixed rim, the
  same sheet in four dimensions, a closed lumpy ball, the icosahedron on the unit sphere,
  curves in space and in the plane, a curve on a sphere, a curve on a convex constraint, two
  layers and a curve in a torus) and the methods to try on each. The integral methods, and the
  area and volume methods for strings and the torus, run in the linear, quadratic and Lagrange
  (orders 2 and 3) models. For every method, the forces must be the slope of the energy along a
  direction, and the change of the forces along the step of `hessian` must be minus the
  gradient, since the Hessian times that step is. Both use only Evolver's own numbers, so no
  formula is needed for the method. On a sphere (`RADIAL`), where `v_force` is the force
  before projecting to the sphere and `hessian` projects its step back along the radius, the
  step tangent to the sphere is recovered exactly, and the parts of the forces tangent to the
  sphere are compared, with the term from its curvature. A method without a Hessian must make
  `hessian` stop with an error, and a method that does not apply to a surface (`REFUSED`) must
  be refused with its error, leaving Evolver usable.
- **Content of a wall** (`content_wall_` cases). A body closed by the content integral of a
  straight wall, a blob of string or a tetrahedron, with the wall as a level-set constraint
  (with and without `convert_to_quantities`) and as a parametric boundary. The volume must be
  the true one, before and after refining. With only the vertices on the wall free, one volume
  correction after raising the target by eps must leave an error of order eps^2, which needs
  the right volume gradient there, and the pressures of the three must agree.
- **Eigenvalues with `linear_metric`** in the quadratic and Lagrange models (`EIGEN` in
  `methods.py`), for a flat square film and a straight string with fixed ends. The quadratic
  model and Lagrange order 2 must give exactly the eigenvalues of P2 finite elements on the
  same mesh; order 3 must lie above those of the smooth problem and closer to them.
- **Hessian tools beyond `hessian`.** A straight string of 8 edges with `linear_metric` has
  eigenvalues in closed form (`string_eigenvalues`): `ritz`, `lanczos`, `eigenprobe` and the
  eigenvalue choices of `hessian_menu` are checked against them, and the menu's dump files
  must give the Hessian, the metric, and factors that multiply back to the shifted matrix.
  Plain `lanczos` does no reorthogonalization, so only its value nearest the probe is checked.
  `saddle` gets a string whose flat state is a saddle point. With optimizing parameters, the
  energy is quadratic and the fixed quantity linear, so one `hessian` step must land on the
  minimum, worked out in the test. `dirichlet`, `sobolev` and the two area modes must lower the
  area of a bumpy film toward its minimum, and be refused outside the linear soapfilm model.
  A bubble on one-sided constraints must keep its volume, and `h_inverse_metric` must move a
  closed string by the discrete surface-diffusion formula, keeping its area.
  `hessian_menu_choices`: X must take a Ritz vector by number or as a combination such as
  `2 v1 - v2` or `-v2+0.5v1` (checked through the dumped solution), and refuse numbers out of
  range; the constraint matrix dumped by D must be the same with sparse and dense constraints;
  the debug printing of choice 9 must work with sparse, dense and augmented constraints;
  choices before step 1 must be refused, and YSMP with a constraint. `linear_metric_dump`: the
  metric of a sheet in the simplex model must be the soapfilm model's, `hessian_normal_perp`
  must leave a flat sheet's metric alone and shrink a curved one's diagonal, and optimizing
  parameters must be refused.
- **Commands written back.** `print` of a procedure, and `dump`, write the parsed commands back
  as text. `commands.py` holds groups of command lines; `command_print_<group>` defines each
  as a procedure, prints it, reads the printed text back as a new procedure and prints that.
  Both printings must succeed and agree. `dump_commands` runs procedures, dumps, loads the
  dump, runs them again and dumps again: the results and both dumps must agree, constants must
  keep every digit, and certain commands must appear in the dump. These runs are limited to
  1 GiB of memory (`memory=` in `evolver()`), because a fault in printing can loop until memory
  runs out.
- **Commands run** (`command_run_<group>`). Each command line of `commands.py` is also run once,
  in its own Evolver on `cube.fe` with constraint 5 and boundary 1 added (`RUN_MODEL`): it must
  not crash or hang, give no internal error, and leave Evolver taking commands. Commands that
  ask for input get their answers (`RUN_REPLIES`), `shell` is left out, and `quit` need only
  end cleanly. In the asan suite this sweeps the command evaluator for memory errors.
  `read_internal_variables` and `read_togglenames` read every name in those tables of
  `lexyy.c` in an expression, and some toggles must read back as set; `constraint_global`
  checks that `set` and `unset constraint N global` refuse a number that is not a constraint.
  The groups `toggles`, `letters` and `element_values` reach the toggles, single-letter
  commands, element attribute assignments and iterators that no other line runs.
  `command_values` runs the lines of `VALUES` in `commands.py` the same way and checks their
  output: internal variables, element attributes and optimizing parameter attributes set with
  each assignment operator, matrix functions, and arrays. Arrays other than real, integer and
  string must be refused (ERROR 6135), and string arrays must refuse whole-array operations
  (6136), numbers, and use as numbers (6137, 6138), while string items still copy one at a
  time. The `datafile_array_*` and `datafile_string_array_number` cases refuse the same
  arrays in a datafile.
  `string_edge_bodies` sets and unsets the body on one side of an edge in the string model
  (two cells sharing an edge): `check` must find nothing, the cell areas and edge bodies must
  be as expected, and an edge that cannot join the cell's chain must be refused unchanged.
- **Dumping and reloading** (`dump_reload_` cases). Every sample in `fe/` and every fixture
  (except the content ones, which need macros), and the cube refined, quadratic, in Lagrange
  order 3, converted to named quantities, and with extra attributes of every type, set or not,
  and `cat.fe` with a boundary attribute. After one `g`, so that the Lagrange multipliers a
  dump keeps are set, the surface is dumped and the dump loaded: it must load without errors,
  give the same surface (energy, volumes, element counts, a sum over the vertices, the
  attribute values) to 1e-12, and the same after `g 5` on both to 1e-8; and dumping it again
  must give the same file, but for the header and comments. `unset_attribute` prints and lists
  attributes naming boundaries, constraints, quantities and method instances that were never
  set, on a surface with none.
- **Built-in symmetry groups** (`symmetry_` cases, and `sym_` surfaces in the method cases).
  For `rotate` (also with `generator_power`), `flip_rotate`, `cubocta`, `xyz`, `cubelat`,
  `central_symmetry`, `screw_symmetry` and `quarter_turn`, `wrap_vertex` must move a point as
  the group's model in `methods.py` (`SYMMETRY`) does, and `wrap_compose(a,b)` must act as `a`
  after `b`, and `wrap_inverse(a)` undo `a`, for every pair of a list of elements. The
  `symmetric_sheet` is the curved sheet with each vertex in a frame of its own: vertex v at
  h_v^-1 of its place, and edge u -> v wrapped by h_u^-1 h_v. Each facet is then a copy of the
  plain sheet's, moved by an element of the group, so the area and the edge lengths must be
  those of the plain sheet, in the linear and quadratic models, and stay so, passing `check`,
  after `wrap_vertex` puts every vertex in another frame. The method cases on these sheets
  check that forces and Hessians come through the groups' pullbacks right. `symmetry_limits`
  covers `wrap_vertex` on a vertex without edges, a new `rotation_order`, `flip_rotate` of odd
  order, and `quarter_turn` without its period.
- **Simplex model changes** (`simplex_` cases). `l` (dividing long edges), `u`
  (equiangulation, in 2D and both tetrahedron flips in 3D), `t` (deleting a tiny edge) and `r`
  on a flat square, the simplex ball, a kite, tetrahedra, a 4-simplex and a simplex curve: the area, or the
  volume, must be kept, the numbers of facets and vertices must be the expected ones (with `l`
  dividing every edge, those of `r`), every facet must stay positively oriented, and `check`
  must pass. `simplex_facet_normal` checks that a facet normal is refused as unavailable, not
  as an internal error.
  `simplex_edge_energy`: a constraint's energy integral on simplex edges must be the exact
  edge integral in dimension 2 and the same after `convert_to_quantities`; in dimension 3,
  where the conversion has no fitting method, `convert_to_quantities` and `hessian` must
  refuse, keeping the energy; and a density on a simplex edge, which is ignored, must be
  warned about. The `simplex_edged_ball` method cases put edges on such constraints, one on
  two of them, so that the forces of the edge integrals are checked.
- **Motion** (`motion_` cases). One step of `g` at a fixed scale on the curved sheet (or a
  curve): the velocity Evolver keeps in `v_velocity` must be its force (`v_force`) turned into
  a vector as the manual describes, at each vertex's place before the step, for a conformal
  metric, the Klein metric, a general metric (with `metric_convert` on, and off), a scalar and a
  tensor mobility, Zener drag, normal motion and area normalization; fixed vertices must not
  move, and each vertex must move by the scale times its velocity.
- **Other methods and checks.** `laplacian_mean_curvature_*`: on a lumpy closed curve and a
  lumpy ball the method's value must be the Dirichlet integral of the mean curvature it keeps
  in `lmc_mean_curvature`, and its force must be along each vertex's volume gradient and keep
  the volume. `content_rank_*`: a string corner between two walls with content, its vertex on
  both, must give the cells their true areas, the same after `convert_to_quantities`.
  `lagrange_average_*`: `V` in Lagrange orders 2 to 4 must put moved nodes of a flat square
  back in their places. `check_*`: `check` must report a body with a facet the wrong way, a
  facet's body set or unset by a command, facets on the same vertices, edges on the same ends
  and loop edges, and nothing on a consistent surface.
- **Integrand components** (`component_counts_` cases). A constraint or boundary whose energy
  and content integrands have different numbers of components must be refused when read, in
  either order, in the string and soapfilm models; matching counts must give the expected
  energy, with the single-component energy summed over the vertices on the constraint.
- **Element values in integrands** (`element_values_` method cases, `moving_values`). Method
  integrands that use values which stay put as the vertices move (extra and indexed
  attributes, `density`, `original`, colors, `fixed`, `on_constraint`, `on_boundary`,
  `hit_constraint`) must give forces that match the energy's slope and a Hessian that matches
  the change of the forces, for facet, vertex and edge integrals in the linear, quadratic and
  Lagrange order 2 models. Integrands using values that change with the vertices (quantity
  values and pressures, `facet_normal`, `vertexnormal`, `edge_vector`), whose derivatives
  leave that change out, must get WARNING 6133 when read; the others must not.
- **Gas diffusion** (`diffusion`). One iteration with diffusion on two cubes sharing a face
  and two string cells sharing an edge, with `diffusion_coeff` or per-element
  `facet_diffusion`/`edge_diffusion`, and in the ideal gas model: each body's target must
  change by scale times coefficient times area (length) times the pressure difference, summed
  over its facets (edges), the outside being at the ambient pressure. Also a loose edge, a
  string cell with no body, and an integer diffusion attribute, which must be refused.
- **Topology in other models.** `refine_boundary`: refining a string on a circular boundary in
  the quadratic model and Lagrange orders 2 and 3, with `interp_bdry_param` off and on, must
  keep every vertex on the circle at its parameter and the length unchanged; with
  `circular_arc_draw`, new quadratic midpoints must lie halfway along their arcs.
  `delete_edge_refusals`: `delete` on a cube edge, refused in the Lagrange model, on a fixed
  edge and between different constraints. `pop_disjoin`: popping a string vertex where four
  cells meet, normally and with `pop_disjoin`, must give the expected counts and let the
  bodies evolve back to their volumes. `boundary_declarations`: named and numbered boundaries
  in any order, forward declarations and boundary options must reach the right vertices, and
  a huge parameter count must be refused without an attempt to enlarge every vertex.
  `check_original_names`: `check` must name an isolated vertex and a bare edge by their
  datafile numbers too.
- **Storage order, detorus and export files.** `storage_order_*` reverses the order of every
  kind of element with `reorder_storage` and `renumber_all`: the surface must stay the same and
  evolve the same, and every vertex must keep its edges and facets. `detorus_*` and `export_*`
  check what `detorus` and the `P` files make of a torus surface in each display mode: the
  same area (twice it in connected mode, where each facet is drawn for both its bodies),
  clipped points inside the cell, and film bodies kept whole. The files are read back in Python
  (`read_off`, `read_binary_off`, `read_quad`, `read_softimage`).
- **Help and broken datafiles.** `help_entries` looks up every entry of `doc/evhelp.txt`.
  `datafiles.py` has broken copies of the cube, each with the first message it must give and
  whether it still loads, among them each mistake a boundary declaration can have.
- **Little memory.** `free_memory_stub.c` replaces `sysinfo()` in the test builds. A case sets
  `EVTEST_FREERAM` to a number of bytes to make Evolver believe that no more is free.
- **One worker.** `one_worker_matches_serial` uses `-p1`, where races are impossible, so
  a failure there is a logic error in the threaded code.

## Adding a case

Add a line to `TRAPPED` (a command that moves vertices) or `CONTEXTS` (an error in some
other setting) in `run.py`. `TRAPPED` lines also run with threads. To compare another
quantity method with and without threads, add it to `METHODS`. A formula to differentiate goes
in `FORMULAS` in `formulas.py`, away from any jump or kink; a command that changes the surface
goes in `surface_cases()` in `run.py`. A command whose printed form should read back goes in a
group of `GROUPS` in `commands.py`, and one whose output is known in `VALUES`. A broken datafile goes in `BROKEN` in `datafiles.py`. A quantity method goes in `CASES` in `methods.py`, with
the surface to use and any attributes it needs. A surface on which some points can slide
without changing the energy, such as midpoints in the quadratic model, needs a spring like
`STIFF`, or the Hessian is nearly singular and the check fails for that reason alone.
