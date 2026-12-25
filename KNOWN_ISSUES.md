# Known issues

Bugs found in this copy of Surface Evolver 2.70a, as of 2026-12-24.
Everything listed as fixed is fixed on `main`; the stock 2.70a release still has it.

**Most important:** results computed with `-p` (threads) before the fix listed under
"Threads" below can be wrong without any message, so repeat those runs. Runs without `-p`
were not affected.

## Open

Every quantity method was checked in two ways: that its forces match the slope of its
energy, and that a surface has the same value on a torus as in ordinary space. The faults
found that way are fixed. Later the Hessians were checked as well, against the change of the
forces (`method_*` cases in `tests/run.py`), and the faults found are fixed too. No other
faults are known.

## Limitations, not bugs

- **`-p` is often no faster, and can be slower, with the linear model.** The work per
  element is too small to make up for the coordination. On a refined `cube.fe`, `g` took
  2.6 s serially and 3.6 s with `-p4`. With `lagrange 4` it helped: 2.3 s serially, 1.1 s
  with `-p8`. Time your own model before choosing.
- **`-p` does not speed up edge swapping.** `u` computes edge lengths in parallel but swaps
  edges in one thread, because neighboring swaps depend on each other.
- **With `-p`, results can differ from a serial run in the last digits**, because the
  threads add numbers in a different order. Steps that amplify rounding error, such as
  `hessian` far from a minimum, can enlarge the difference.
- **The Windows version of the threading code has had little testing.** The full tests run only
  on Linux. GitHub Actions builds the Windows version and runs `tests/smoke.py` on it.
- **`full_gravity_method` comes on top of built-in gravity.** Bodies with a density already
  have gravity, so using the method as an energy as well counts it twice.
- **`normal_sq_mean_curvature` can be extremely large at corners of a surface.** If a vertex
  belongs to only one facet, its formula divides by zero, and rounding makes that a number
  like 1e33. `star_normal_sq_mean_curvature` does the same. Fix such vertices, or use
  another method.
- **`knot_local_thickness` needs two edges at a vertex.** It is `nan` at open ends, and uses
  only two of the edges at a branch. Its total is `nan` for a curve with open ends.
- **`levine_energy` is `nan` where a principal curvature reaches 1/`levine_t`**, since its
  formula takes the logarithm of 1 - curvature*`levine_t`; it warns "Levine energy
  infinite". `levine_t` is 1 unless defined, so a unit cube, with its sharp corners, gives
  `nan`. It is not in the manual.
- **Methods that compare pairs of elements cannot be used for a curve or surface that goes
  around a torus.** Examples are `knot_energy`, `writhe` and `knot_thickness`. Their value is
  for the shape in ordinary space, and such a shape has none. The datafile is refused with
  ERROR 6115. With symmetry groups other than the torus, these methods ignore the wraps.
- **`spherical_arc_length`, `spherical_arc_area_n` and `spherical_arc_area_s` need vertices
  kept on a sphere** around the origin by a constraint. Their forces are right along the
  sphere, but leave out the effect of changing its radius. This is the same in every model;
  it was listed here as a fault of the simplex model by mistake.
- **`ackerman` needs a fixed scale**, as with `m 0.01`, since the scale is the time step. It
  does not work with conjugate gradient or `runge_kutta`, and vertices on boundaries have no
  inertia.
- **`approximate_curvature` needs much smaller steps** than the default mode, as the
  manual explains. Let Evolver choose the scale; a fixed one such as `m 0.02` can make the
  surface blow up.
- **`approximate_curvature` works only with the linear model**, and only for strings and
  soap films. Other models give ERROR 2088 or 6100.
- **`g` in squared gradient mode needs a Hessian** for every energy in use, and stops with
  an error if there is none, as for gap energy. It also converges slowly: use it to get
  near, then `hessian_seek`.
- **Some functions defined with `function` cannot be used on the coordinates** in the
  formula of an energy or constraint, because Evolver cannot differentiate them. `g` and
  `hessian` then stop with ERROR 7768. This goes for functions that print, loop over
  elements, change the surface, assign to global arrays, put a value that depends on the
  arguments in a global variable, or handle whole local arrays, other than by setting or
  scaling all their items. Calls in such a formula may be at most 200 deep (ERROR 7771).
- **The boundary parameters `p1`, `p2` of a vertex cannot be used in the formula of an energy**,
  since they have no derivatives with respect to the coordinates. Such a formula gives
  WARNING 3895 when defined, and `g` and `hessian` stop with ERROR 7774. Write the energy with
  the coordinates; in the formulas of the boundary itself, `p1` can be used as before.
- **`sq_gaussian_curv_cyl` is not implemented.** Its calculation was never written, so it gave
  0, and is now refused with ERROR 6123. `sqcurve2_string` and `sq_mean_curv_cyl` are for
  curves in the plane, and are refused with ERROR 6122 for a curve in space.
- **Films do not pop in the Lagrange model.** `o`, `O` and `pop` stop with ERROR 2855;
  change to the quadratic model to pop, then back. Strings pop in the Lagrange model.
- **Recursion has a limit.** Functions and procedures with arguments may call each other
  100,000 deep. Commands that run themselves, and attribute formulas that use themselves, may
  go 800 deep, or 200 in a thread other than the main one. Beyond that comes ERROR 7772.
- **In squared gradient mode, `g` shows the area as 0**, since only the squared gradient is
  calculated. Turn the mode off and `recalc` to see it.
- **In squared gradient mode, `total_energy` can be larger than the value a seek prints.**
  With `hessian_normal on`, the seek ignores forces along the surface, while `recalc`
  includes them.
- **`dirichlet` and `sobolev` work only on soapfilm surfaces in the linear model**, and
  are refused elsewhere (ERRORs 6128 and 6129). They move only the corners of plane
  triangles. Plain `lanczos` does no reorthogonalization, so only its eigenvalue nearest
  the probe is reliable; choice R of `hessian_menu` gives them all.
- **Softimage files (`P 5`) are written only for soapfilm surfaces in 3 dimensions**, and
  refused elsewhere (ERROR 6130). They have the surface as stored, so in the torus model
  facets that wrap are not unwrapped.
- **`detorus` of a string torus gets the edges right, but not the cells.** It rebuilds the
  cells from the edges afterwards, and in every display mode some come out wrong; as the
  manual says, patching up may be needed. For film surfaces in connected mode each body is
  kept whole.
- **Content of a boundary counts with the opposite sign to that of a constraint.** Where a
  constraint's content would be added to a body, a boundary's is subtracted. `column.fe`
  relies on this, so it is kept; the manual now says so.
- **String and element attributes are of little use.** A string attribute cannot be
  assigned by a command, and an element attribute (`vertex_type` … `element_id`) cannot be set
  by a command or, usefully, in a datafile, where the elements it names are read later. `sum`
  over a string attribute stops with "Internal error: Stack misalignment".
- **The simplex model's own Hessian code is never used.** `hessian` and the other Hessian
  commands first convert a simplex surface to named quantities (or, with `-a-`, refuse it with
  ERROR 1597), so `simplex_hessian` and the functions it calls cannot be reached.
- **Edges in the simplex model carry only constraint and quantity integrals.** A density on
  a simplex edge is ignored; it gives WARNING 6131 when read.
- **Integrand values that move with the vertices are constants to the derivatives.** A method
  integrand may use quantity values and pressures, `facet_normal`, `vertexnormal` or
  `edge_vector`; they enter the energy, but the forces and Hessian leave out their change.
  Such an integrand gives WARNING 6133 when read.

## Fixed

### Errors in the middle of a command

| Problem | Commit |
|---|---|
| An error during `g` or `hessian` left the vertices moved, and `total_energy` zero or out of date. A later `hessian` could crash. The old surface is now restored | `c672988` |
| The same for `j` | `2fbae4d` |
| `P 1` and `P 2` asked "Do normal interpolation?" again and again, without end, when the input ended there; they now give up the file. A file given up kept its name for the next one, and an empty name wrote a file called `.quad` | `7cfce3f` |
| `wrap_vertex` on a vertex without edges looped for ever | `b616727` |
| With `metric_convert on` and any Riemannian metric, `g` never ended: the conversion ran a loop over all vertices inside the loop over vertices, reusing its variable, and used one vertex's force with every vertex's position | `944444a` |
| `metric_convert on` or `off` gave "Internal error: Token number ... does not have token name"; only the synonym `metric_conversion` worked | `944444a` |
| A simplex curve (`surface_dimension 1` in the simplex model) would not load: ERROR 1813, "Dimension too low" | `944444a` |
| A facet normal asked for in the simplex model was refused as an internal error; it is now refused as not available | `944444a` |

### Wrong results

| Problem | Commit |
|---|---|
| `longj` did not recalculate, so `total_energy` and other totals stayed out of date until the next `recalc` | `c47bfbc` |
| The squared gradient ignored fixed volumes and quantities, so it did not reach zero at equilibrium (4.82 instead of about 0 on the cube). `hessian_seek`, and `S` in `hessian_menu`, minimized the wrong quantity in this mode, and wrong body pressures were stored | `d3577c6` |
| The same remained where vertices can move along a boundary | `dfd0496` |
| In the quadratic model, surfaces in two dimensions had a wrong area (1.03 instead of 2.01 on a test sheet) and `nan` forces | `7b481c3` |
| In the quadratic model, strings with gravity had a wrong energy, total length and forces, as on `slidestr.fe` | `7b481c3` |
| 41 methods meant only for the linear model, including most knot energies, also ran in the quadratic and Lagrange models, where they gave wrong values, wrong or `nan` forces, or hung. They are now refused there with ERROR 6102 | `c2a36f5` |
| With an energy that works only in the linear model, such as `hooke_energy`, `linear` after `lagrange 3` stopped halfway, and every later command failed | `c2a36f5` |
| After `convert_to_quantities`, or `lagrange 3` followed by `linear`, seven methods that use lengths of edges or areas of facets gave wrong values and forces, such as `uniform_knot_energy` (0 on a test curve), and four knot energy normalizers hung | `5f17705` |
| After `convert_to_quantities`, `total_length` and `total_area` could be too large with those methods, or with any energy quantity when using `-p` | `5f17705` |
| A `define` command with an error, such as an unknown name in an integrand, left a half-defined quantity or method instance. Using it crashed, later commands could print repeated values, and the name could not be defined again. Such a definition is now dropped as a whole | `133b245` |
| Setting the `modulus` of a method instance to 0 left its last value in the total energy | `48ab306` |
| A `define constraint` or `define boundary` with an error left it half defined, and using it then crashed. Such a definition is now dropped as a whole, and an older one of the same name is kept | `09c4cf0` |
| An extra attribute with a formula was refused in a datafile with ERROR 2099, also the examples in the manual, and a surface with such an attribute could not be loaded again after `dump` | `6697fc8` |
| `print` of one such attribute, as in `print vertex[3].newx`, showed the value stored last, or 0, without using the formula | `b59ad00` |
| `binary_printf` with `%f` wrote wrong bytes in the byte order that the machine does not use, which is `big_endian` on PCs | `def43c1` |
| After `convert_to_quantities`, redefining a constraint without the energy it had gave WARNING 1253 at every evaluation | `4e34756` |
| `set ... boundary` crashed for a boundary with an energy defined by a command, and after `convert_to_quantities` the energy was left out. Defining a boundary with an energy or content now converts to named quantities, as loading a datafile does | `640c4a7` |
| Deleting or weeding edges next to a boundary with content could reverse the sign of that content, so body volumes were wrong. Weeding `column.fe` gave a volume of -0.0002 instead of 0.0005 | `13bfbc4` |
| Content on a boundary was left out of body volumes, or gave ERROR 1566, if the boundary was defined or set by a command, and `unset` did not remove it | `8200469` |
| `metric_edge_length` used stale edge vectors, so its value was 0 or wrong, and its forces were wrong, in every model. In the linear model `g` crashed. It now also works on the edges of soap films | `5ae0721` |
| `metric_facet_area` crashed in four or more dimensions as soon as forces were needed | `5ae0721` |
| With a `metric`, `total_length` and the length of every edge were 0 after `convert_to_quantities` and in the quadratic and Lagrange models, which also changed the steps of `g` | `3327d5f` |
| After converting, a quantity with the method `metric_facet_area` doubled `total_area` | `b45010e` |
| With a `metric` or `conformal_metric`, edges with a tension crashed Evolver in soap films in the linear model | `059aa59` |
| With a `klein_metric`, the forces of edges ignored their tension in the linear model, though the energy did not. With `convert_to_quantities` they were right in strings | `18abfc8` |
| In soap films, the tension of edges was left out of the energy after `convert_to_quantities` | `d9467c1` |
| In soap films, setting the tension of an edge to 1 was ignored, and so was adding 1 to the tension of an edge or facet | `ee1fed5` |
| `unset` did not bring back the default tension of edges in strings, nor of edges and facets after `convert_to_quantities` | `930d338` |
| In soap films, edges with a tension added string gravity to the energy when a body had a density | `818286c` |
| In the simplex model, quantities on facets were 0 in the linear model, so the energy was lost after `convert_to_quantities` | `ce3d44f` |
| With a `conformal_metric`, the "Euclidean measure" printed by `i` was 0 for strings with `-p`, and too large after showing the area of facets | `99f1654` |
| With a `conformal_metric`, lengths, `total_area` and facet areas were 0 or out of date after `convert_to_quantities` and in the quadratic and Lagrange models. `metric_edge_length` and `metric_facet_area` now also work with a `conformal_metric` | `83c4e93` |
| With a `klein_metric`, the same happened after `convert_to_quantities` | `c27dca7` |
| In soap films in the linear model, `hessian` and related commands ignored the tension of edges, so they moved the surface to a wrong place, with no message | `8f943ce` |
| The linear simplex model ignored a `metric`, `conformal_metric` or `klein_metric` until the surface was converted, with no message | `b307fa1` |
| With a `klein_metric`, the simplex model gave wrong areas for surfaces of more than two dimensions after converting. This is now refused with ERROR 6109 | `4b94a5a` |
| The simplex model with a torus or another symmetry group, which the manual rules out, was accepted. Facets that cross the edge of the cell were measured as if there were no torus (0.36 instead of 1 for a flat sheet), and `lagrange` crashed. This is now refused with ERROR 6121 | `19e0a7c` |
| In the simplex model, edges of more than two vertices lost their second vertex when the datafile was read, and were refined and dumped that way | `9b7dd24` |
| Simplex models with edges could not be converted to the Lagrange model. ERROR 1369 left them half converted | `f2762c5` |
| `edge_k_vector_integral` used the code for faces, so it crashed in models without faces, and elsewhere its values and forces were wrong. It had a Hessian only in the Lagrange model | `1e83d46` |
| With a `k_vector_order` other than the dimension of the elements, `edge_k_vector_integral` and `simplex_k_vector_integral` gave wrong values without a message, or could crash. This is now refused with ERROR 6111 | `ea686af` |
| In the simplex model, raising the Lagrange order, as with `lagrange 3` after `lagrange 2`, crashed. Any change of the order also kept the lock that the graphics window waits for | `1fc4326` |
| In the Lagrange simplex model, `hessian`, `hessian_seek` and `eigenprobe` crashed while `hessian_normal` was on, as it is by default | `589c50f` |
| `quadratic` crashed in the simplex model, or gave a wrong energy. Simplices have no quadratic form. It is now refused with ERROR 6113 | `ba3d042` |
| In the simplex model, `sq_mean_curv_cyl`, `sq_gaussian_curv_cyl`, `levine_energy`, `star_gauss_curvature`, `sq_gauss_curvature`, the `star_*sq_mean_curvature` methods, `stokes2d` and the `sqcurve*_string` methods gave 0, since they need facet-edges. They are now refused with ERROR 6118 | `0d86603` |
| Converting a simplex surface to the Lagrange model left the new points between fixed vertices free, so a fixed boundary moved away, with no message | `2bc4ea2` |
| The same conversion left the new points off the constraints of the vertices around them | `b4ae0c1` |
| `uniform_knot_energy`, also used by the keyword `insulating_knot_energy`, was 4 times too large, because it gave each vertex the whole length of its edges instead of half. Its forces did not match it. **Its values are now 4 times smaller than before** | `b0f54f9` |
| `knot_thickness_p` and `knot_thickness_p2` had the same fault. **Their values are now 2 and 4 times smaller than before.** The forces of `knot_thickness_p` also ignored an effect at open ends | `c3a8125` |
| `facet_knot_energy` weighted one vertex of each pair by the length of its edges instead of the area of its facets, and the other by all of that area instead of a third, so its value was wrong. Its forces did not match it, and were also wrong at borders and branches of the surface. **Its values are now different** | `f31341f` |
| `facet_knot_energy_fix` used whole instead of a third of the areas, and its forces did not match it. **Its values are now 9 times smaller than before** | `825d1af` |
| `bi_surface` had the same fault. **Its values are now 9 times smaller than before.** In four or more dimensions, its forces were also wrong in all but the first three coordinates | `28a4c49` |
| The manual said that `knot_power` sets the power of `facet_knot_energy` and `facet_knot_energy_fix`. It is `surface_knot_power`, with default 4 | `7d8747a` |
| The forces of `proj_knot_energy` did not match its energy, because of a wrong exponent. Its energy was right | `5bda501` |
| The forces of `proj_knot_energy` left out pairs of edges where one points straight at the middle of the other | `8ccda5e` |
| `proj_knot_energy` was `nan` for such pairs when `knot_power` was not an even number | `24d83f9` |
| The forces of `eff_area_sq_mean_curvature` and `normal_sq_mean_curvature` did not match the energy at free edges of a surface. With `h_zero`, nor did those of `sq_mean_curvature`, also where more than two facets meet | `074a2e6` |
| The built-in curvature energies (`SQUARE_CURVATURE` and `mean_curvature_integral` at the top of a datafile) had the same fault with `effective_area`, `normal_curvature` or `h_zero` | `13621b6` |
| With a vertex attribute `h_zero`, the forces of `normal_sq_mean_curvature` used the value of the wrong vertex, also on closed surfaces | `bb409d5` |
| `g` never ended with these three methods if a vertex of a facet also had an edge without facets | `fe981ff` |
| With `boundary_curvature`, the forces of all curvature energies were wrong next to fixed vertices and boundaries | `268b344` |
| The three methods gave no forces to vertices on a parametric boundary, though they change the energy of their neighbors | `dc99811` |
| The forces of `mean_curvature_integral` at the top of a datafile left out many edges if a vertex was exactly flat | `7ecebf8` |
| The forces of `mean_curvature_integral` at the top of a datafile were wrong with `normal_curvature` | `1dc0bac` |
| With `h_zero`, the built-in curvature energy was not projected to constraints as the manual says and as the named method does, and its forces did not match it. **Its values are now slightly different**, but only for vertices on constraints | `a93bc00` |
| The forces of all curvature energies were wrong at vertices on curved constraints | `f601812` |
| The forces of all curvature energies were wrong with `self_similar` | `02a28a9` |
| The forces of `knot_thickness_0` did not match its energy at branches of a curve or if there was a vertex without edges, because they assumed one or two edges at each vertex | `63d33f1` |
| `knot_thickness_p` had the same fault | `ea5ffcc` |
| `knot_thickness_p2` had the same fault, was `nan` for curves with open ends, and used only two of the edges at a branch. It now uses all pairs of edges, and nothing at an open end. **Its values are now different** for curves with branches | `fc32364` |
| `knot_thickness2` was also `nan` for curves with open ends, and also used only two of the edges at a branch. **Its values are now different** for curves with branches | `8fc8b48` |
| `ddd_gamma_sq` gave wrong values and forces on a torus where the curve crosses the edge of the cell (41.3 instead of 193.7 on a test curve) | `eded53a` |
| Methods that compare pairs of elements gave wrong values and forces on a torus where the surface crosses the edge of the cell: `knot_energy` and the other `..._knot_energy` methods, `bi_surface`, `johndust`, `charge_gradient`, `writhe`, `true_writhe`, `average_crossings`, `true_average_crossings` and the `knot_thickness` methods. `buck_knot_energy` could stop with ERROR 1543 | `d3feebf` |
| `circular_arc_length` used only x and y in the quadratic model, though the manual allows any dimension: a unit circle in a tilted plane had length 4.95. In space its `g` and `hessian` also wrote past the end of arrays on the stack | `e0ed7a3` |
| `sq_mean_curvature` and `square_curvature` with `h_zero` or `self_similar` in two dimensions gave `nan`, or numbers that changed with unrelated parts of the datafile, because the normal of the surface was made from unset memory. A surface in the plane has no normal, so these are now refused with ERROR 6116 | `1c9d8e7` |
| `effective_area` for a surface in two dimensions made squared mean curvature 0 or a number that changed with unrelated parts of the datafile, and stopped motion with "Zero area star" in named-quantity mode. `normal_curvature` in the datafile, which skipped the check of its command, gave `nan` or 0. Both need the normal of a surface, so both are now refused there, in the datafile with the errors of their commands; strings in the plane keep `effective_area` | `af99188` |
| `effective_area` and `normal_curvature` did not change `square_curvature` after `convert_to_quantities` or with `-q` (4.61 instead of 4.76 on a test surface with `effective_area`). Named quantities now use `eff_area_sq_mean_curvature` or `normal_sq_mean_curvature`, also when the toggles change later | `3ce4db3` |
| `levine_energy` wrote past the end of arrays on the stack in its forces at a vertex with more than 10 neighbors, so forces there could be wrong (by 0.038 on a test surface). It also kept about 11 KB more memory after every evaluation of such a surface, and gave wrong values outside 3 dimensions, where it is now refused with ERROR 6117 | `b274d92` |
| `g` in squared gradient mode searched in the wrong direction, so the squared gradient could go up instead of down | `f234b43` |
| `full_gravity_method` always gave 0, so it added no gravity to the energy. It now gives the same value as built-in gravity | `1eccd4b` |
| `stability_test` could print wrong ratios, with no message, on surfaces with fixed or constrained vertices (1.0 instead of 4.53 on `quadm.fe`) | `007f966` |
| `true_writhe`, `writhe` and `twist` gave arbitrary values in the plane, because they use a third coordinate. They are now refused with ERROR 6101 unless the space has three dimensions | `94bb333` |
| `twist` gave an arbitrary value or `nan` where neighboring edges lie in a line, as always after `r`. Such edges now count as one long edge | `0d31f00` |
| `sq_torsion` gave an arbitrary value or `nan` where neighboring marked edges lie in a line, as always after `r`, so `g` and the energy failed there. Such edges now count as one long edge, and the forces match | `9a14d39` |
| `sq_torsion` gave wrong values and forces on a torus where the curve crosses the edge of the cell (5.49 instead of 10.08 on a test curve) | `9a14d39` |
| `sq_torsion` outside three dimensions is now refused with ERROR 6101 | `9a14d39` |
| With `approximate_curvature`, vertices on boundaries moved by the wrong amount | `c11fce2` |
| In the simplex model, the forces of `facet_knot_energy`, `facet_knot_energy_fix` and `bi_surface` left out the change of areas, and those of `facet_knot_energy_fix` also the change of distances, so they did not match the energy | `8d53af2` |
| In the simplex model, the same methods gave each vertex a third of its facets in every dimension, so values for surfaces of three dimensions were 16/9 times too large. **Their values are now different** for surfaces of other than two dimensions | `3ad9c90` |
| In the simplex model, `facet_knot_energy_fix` used only the first two vertices of each listed edge, so its value depended on which edges the datafile lists, and was 0 with none. It now uses every pair of vertices that share a facet, once. **Its values are now different** for most simplex surfaces | `3eb7cb3` |
| `ackerman` gave no inertia: declared before the other energies it did nothing, and declared after them nothing moved. Now forces become accelerations wherever it is declared, also with constraints, fixed volumes and `-p`, and velocities are restored if a step fails | `fca9822` |
| `bouzidi`, which is not in the manual, was only a framework that gave 1 for every facet and no force. It is now refused with ERROR 6120 | `5f0d15e` |
| `runge_kutta` moved by the last of its four stages alone, so it was no more accurate than ordinary steps (0.909525 instead of 0.904837 on a test vertex). Optimizing parameters and `scale_scale` were not taken into account, and an error during a step left the scale at half. It is now of fourth order, also with constraints, boundaries, fixed volumes and `normal_motion`. **Motions with it are now different** | `76c43eb` |
| `set name := value`, for a new name, defined a variable called `set`. For a variable that exists, use `name := value` | `d8ab46f` |
| Macros (`#define`) with names of 30 characters or more were never recognised. The first 63 characters now count | `d8ab46f` |
| Only the first 100 characters of `transform_expr` were kept, so a long expression was wrong in `print`, in dumps and when it was evaluated again. The limit is now 999 | `d8ab46f` |
| Choosing Metis ordering for `hessian` installed the MKL solver, in versions built with Metis | `d8ab46f` |
| Assigning to an attribute that holds an element or a pointer also ran the assignment for the types after it. Found by reading | `d8ab46f` |
| Three messages about an edge left out the first digit of its number | `d8ab46f` |
| Commands on whole arrays used the sizes of the wrong indices when some indices were given, so `c := 2*(a[1]*b)`, `c := a[1]+b[2]`, `c := 3*a[1]` and, for three or more remaining indices, `c[1] := a[1]` could give zeros or wrong values, or crash | `e703974` |
| `c += a*b` for arrays, and the same with `-=`, `*=` and `/=`, added the factors instead of multiplying them, and wrote past the end of `c` | `e703974` |
| Products of arrays with three or more indices could read unset pointers | `e703974` |
| The dot product of integer arrays read them as real numbers | `e703974` |
| An array product, sum or multiple assigned to an array with a different number of indices, or a product to one of a different size, gave part of the result or wrote past the end. These now stop with ERROR 7766 or 4530 | `e703974` |
| A line of more than about 200 characters, typed or piped in at the prompt, was read in pieces, so a name or number at the join was cut in two: a syntax error or a wrong value. There is no limit now | `2241a35` |
| The Hessian of a formula with a power other than a whole-number constant, as in `x**2.5`, `x^y` or `x^pp`, was wrong, so `hessian` converged slowly or not at all. Forces were right | `6abd1de` |
| Forces from `incompleteEllipticF` were wrong if its second argument depended on the coordinates | `6abd1de` |
| In the formula of an energy or constraint, `x[1]` was a component of the edge vector or facet normal for integrals over edges and facets, and never had derivatives. It is now the same as `x` | `6abd1de` |
| Forces and Hessians of a formula that calls a function with arguments used the wrong numbers for the rest of the formula | `6abd1de` |
| Forces and Hessians treated a function defined with `function` as a constant, so with arguments that depend on the coordinates, as in `fn1(x,y)`, the surface moved wrongly. The energy was right | `34813ab` |
| Forces of a formula with the power -1 of something that depends on the coordinates, as in `(x+2)^(-1)` or `x*(y+z)^-1`, had the wrong sign for that part, and its Hessian was wrong as well, so the surface moved wrongly. The energy was right, and `1/(x+2)` was not affected | `e0267ca` |
| With `function_quantity_sparse on`, the default, the Hessian of a compound quantity, as in `quantity q energy function m1.value*m2.value`, was wrong for terms that combine two methods when a method included a fixed vertex, so `hessian` took a wrong step. The gradients at fixed vertices were written past the end of a row of the low-rank vectors, into the next method's row | `fca24b0` |
| With the boundary parameter `p1` in the formula of an energy, `g` and `hessian` moved the vertex wrongly after WARNING 3895, and `hessian` could raise the energy, as on a helix where 4.15 became 5.57 instead of 3.12. They now stop with ERROR 7774 | `fca24b0` |
| `hessian` stopped with ERROR 1016 for a formula with an element reached through another one, as in `edge[2].vertex[2].y` | `fca24b0` |
| `circle_willmore` had no Hessian, so `hessian` and eigenvalues ignored it, and its forces divided by zero where the angle between circles was 0 | `efe7858` |
| The Hessians of `SVK_elastic` and `neo_hookean` were wrong, so `hessian` took wrong steps. Their energies and forces were right | `efe7858` |
| The Hessian of `hooke3_energy` was wrong for an edge exactly at its rest length | `efe7858` |
| With `square_curvature` and `conf_edge on`, the forces were not the slope of the energy: the gradient of each facet's area was divided by the other facet's area. On a test surface they were 2.6% off | `efe7858` |
| `sqcurve2_string` and `sq_mean_curv_cyl` were accepted for a curve in space, where their forces were wrong (44% for `sqcurve2_string`). They are now refused with ERROR 6122 | `efe7858` |
| `facet_merge` could merge the wrong vertices with each other unless both facets had bodies, or a different vertex into one the facets share, which left a tangled surface | `e965fa5` |
| Popping a vertex in the corner of three constraints took it off the first one, even if an edge there was still on it. It now comes off one that no edge is on, or stays | `e965fa5` |
| Popping the end of a triple line in the corner of two constraints chose between them by an unset direction, so the same command could give different surfaces. The end now goes to the one the line is more perpendicular to | `40dd8e1` |
| After an error in the formula of an attribute, automatic recalculation stayed off, so areas, volumes and energies were out of date after a change to the surface | `b863dc3` |
| In the simplex model, deleting several facets in one command used outdated lists of the facets at each vertex, so the lists no longer matched the surface | `b70752e` |
| In the simplex model, deleting a facet did not compare all its edges, nor all coordinates in more than three dimensions, so it could remove an edge that was not the shortest | `b70752e` |
| In the simplex model, deleting an edge treated its second end as an ordinary vertex even if it was on a boundary. Found by reading | `b70752e` |
| `O` or `o` refined a fixed film edge without end (a hang), and refined a wall line where two films meet at less than 120 degrees from 30 edges to over 2000 | `31c262c` |
| Where two films meeting on a wall split apart, `two_split` left vertices without edges, duplicate edges and a duplicated fixed corner | `31c262c` |
| `rebody` in the string model gave the new body a copy of every facet, left the old facet empty, and made lists of facets that never close (ERROR 4221) | `31c262c` |
| `facet_crosscut` with one vertex off a closed facet made a facet that never closes. It is now refused with ERROR 5679 | `31c262c` |
| Popping films in the Lagrange model gave wrong body volumes, one negative, and in `lagrange 3` "Internal error: Trying to free invalid element". It is now refused with ERROR 2855 | `31c262c` |
| `mean_curvature_integral` could give rim edges, on one facet, ±π times half their length instead of 0, so the energy was wrong and jumped with the slightest move. It depended on rounding: builds that fuse multiply-adds, such as with `-march=native`, were affected | `b0bf608` |
| Refining with `bezier_basis on` in a torus moved vertices by a period, so the area grew about tenfold (3.35 to 37.1 on `twointor.fe`) | `219597c` |
| `pop_quad_to_quad` on a quadrilateral split into many facets could stop halfway (ERROR 2820) and leave a broken surface, which `C` rejected. It now checks first and stops with the old quadrilateral collapsed (WARNING 6127). It and `pop_tri_to_edge` also freed edges that `delete_edge` had refused to delete | `7d9deb8` |
| `dirichlet` and `dirichlet_seek` always stopped with "Internal error: Empty linear system": they cleared their linear system right after building it | `ce7aa9b` |
| `sobolev_mode on` switched `dirichlet_mode` instead, so Sobolev mode never came on | `ce7aa9b` |
| `dirichlet` and `sobolev` in the quadratic and Lagrange models moved only the corner vertices and raised the area; in the string model they did nothing. Now refused with ERRORs 6128 and 6129 | `ce7aa9b` |
| A body with fixed volume on one-sided constraints (`nonnegative`, `nonpositive`) never held its volume once the correction pulled vertices off a constraint: it overshot, and pressed between two plates the volume swung between 1 and 0.94 | `ce7aa9b` |
| `print` of a procedure, and `dump`, wrote some commands in a form that does not read back: `body-metis`, `long_jiggle`, `zoom` without a space between its arguments, `showq` as `simplex_to_fe`, `close_show` as `showq`, `no_hessian_normal` as `hessian_normal`, and a quantity's `modulus` and `volconst` under wrong names | `5fc6809` |
| `print` of a procedure, and `dump`, stopped with an Internal error at `unset … density`, `bare`, `noncontent`, `no_display`, `hit_partner` or `bodies`, `help` with a keyword, set or unset of `triple_point`, `tetra_point` or `axial_point`, or a quantity's `.tolerance` | `5fc6809` |
| Constants in procedures were dumped with 15 digits, so `4*pi` changed in its last digit on reload. They are now written with the fewest digits, 15 to 17, that read back exactly | `5fc6809` |
| `renumber_all` turned empty links into ids of other elements (the ends of a string's chain of edges, edges on no facet, vertices with no edge) and never renumbered a vertex's facet link. A string body lost its constraint content: on `slidestr.fe` its volume went from 0.627 to 0.680 | `7cfce3f` |
| Binary OFF files (`P 7`, `binary_off_file`) gave edges the wrong colors, and had a phantom edge when no edge was drawn | `7cfce3f` |
| A fixed volume or quantity with free vertices on a parametric boundary was held with a wrong correction step, and the pressure was wrong, unless the boundary's parameters measured arc length: the volume correction took plain dot products of parameter vectors. On a wall `x = p1`, `y = p1/2` one correction missed by 25% and pressures were off by 0.3% (strings) and 0.9% (films) | `b7775ef` |
| `facet_general_hi_d_integral` gave `hessian` the gradient of only the first vertex of each facet, and its Hessian left out the sign of a facet on a boundary with negative orientation | `b7775ef` |
| A dump of a surface with extra attributes of the string, element (`vertex_type` … `element_id`), boundary, constraint, quantity, method instance or procedure types could not be loaded: unset values were written as `""`, `none`, a name or nothing, and set boundaries and constraints as a bare number. Unset values are now left out, and set ones written `boundary 1`, `constraint 1` | `caaa86f` |
| A datafile could not give a value to an attribute of a non-numeric type (it read the attribute's name as the value), nor to a `uint` or `long_int` attribute, nor declare a `string` attribute | `caaa86f` |
| `list facetedge` wrote the values of extra attributes without their names | `caaa86f` |
| `wrap_compose` and `wrap_inverse` gave wrong results for negative elements, as in `rotate`, `flip_rotate`, `xyz` and `screw_symmetry`: the arguments went through `unsigned int` | `b616727` |
| In `cubocta` and `cubelat`, about a third of the products were wrong, so a facet whose edge wraps do not commute had the wrong area and other energies, and `wrap_vertex` moved edges wrongly | `b616727` |
| In `quarter_turn`, products dropped multiples of four quarter turns from the z power, and forces and Hessians were wrong wherever an element turns, the force pullback writing into its input | `b616727` |
| After a new `rotation_order` or `generator_power`, `wrap_vertex` and `wrap_compose` used the old one until the next `recalc` | `b616727` |
| The toggles `star_finagling`, `force_deletion`, `circular_arc_draw`, `rotate_lights`, `interp_normals`, `squared_gradient`, `mkl` and `jiggle` read as 0 in expressions, with "Internal error: Toggle value omitted"; `area_fixed` and `fixed_area` at the prompt gave "Unknown MAKENODE" | `2d6bf72` |
| `gap_constant` and `spring_constant` could not be read in an expression (syntax error) | `2d6bf72` |
| Reading `corona_state` in an Evolver without MPI gave "Internal: illegal variable number" | `2d6bf72` |
| In the simplex model `l` divided an edge shared by several facets once for each, leaving overlapping facets and the wrong area (11.64 for 9.81 on a ball) | `944444a` |
| In the simplex model in two dimensions, `u` gave one of the two new triangles the wrong orientation | `944444a` |
| A constraint or boundary whose energy and content integrands had different numbers of components was accepted: with content second only a warning, with energy second nothing. Components that were never given were then evaluated ("Internal error: eval_all expression node null") or ones that were given silently dropped. Such a datafile is now refused (ERROR 1695 or 1381) | `ab0e164` |
| A constraint energy integral on the edges of a simplex surface was evaluated at each edge's midpoint only, while `convert_to_quantities`, which `hessian` runs, uses Gauss points: the energy jumped on conversion and the Hessian was of a different energy than the forces. In dimension 2 the same Gauss points are now used | `b7f019d` |
| The forces of a constraint energy integral on a simplex edge used a wrong k-vector for a second point, or a second constraint on the same edge | `b7f019d` |
| In a simplex surface of dimension 3 or more, `convert_to_quantities` and `hessian` turned a constraint energy on edges into a method for one-dimensional edges, doubling the energy; `hessian` blew it up. They now refuse (ERROR 6132) | `b7f019d` |
| In method integrands, `hit_constraint` in the forces and Hessian tested the wrong constraint and left a stray value that changed the terms before it, so `va[3]+0.3*(hit_constraint 1)` gave forces that did not match the energy | `f0e6948` |
| With gas diffusion in the string model, edges on the outside lost gas at the full body pressure, ignoring the ambient pressure of the ideal gas model, so cells at ambient pressure still leaked | `4d4f4cf` |
| With gas diffusion in the string model, an edge whose first cell had no body was skipped, even with a body on its other side | `4d4f4cf` |
| A `facet_diffusion` or `edge_diffusion` attribute that was not real was read as a real; it is now refused (ERROR 6134) | `4d4f4cf` |
| Refining edges on a boundary in the Lagrange model with `interp_bdry_param` gave new nodes the mean parameter of a neighbor and the far end of the edge, so the string doubled back (an arc of 2.1 became 3.46 long in order 2) | `ef0bc0f` |
| `hessian_menu` choice X took a missing coefficient in a combination as 0, so `v1 + v2` gave no direction | `ef0bc0f` |
| `check` gave an element's new number where it meant its datafile number ("originally vertex 9" for vertex 20) | `ef0bc0f` |
| Arrays and array attributes of types other than real, integer and string (`uint`, `char`, `vertex_type` ...) lost every value assigned; they are now refused (ERROR 6135) | `3b1cc05` |
| Items of string arrays were used as numbers (`rr[1] := ps[1]`, `ps[1] + 1`, comparisons), and numbers were put into string arrays; both are refused (ERROR 6137). `ps[2] := ps[1]` did nothing | `3b1cc05` |
| A number in a datafile string array initializer was dropped without a message | `3b1cc05` |
| `corona_state := ...` gave internal error 1209 in a build without MPI | `3b1cc05` |
| `print` of a procedure gave `(unknown)` for `transform_depth`, `ee.facetedge`, `fe.edge`, `fe.facet` and `body.centerofmass` | `3b1cc05` |
| In the string model, setting the body of an edge that could not join the cell's chain left a facet-edge off the chain, and `check` errors; it is now refused (ERROR 2058) | `3b1cc05` |

If you used `squared_gradient on`, or `G` in `hessian_menu`, on a surface with a fixed
volume or quantity, repeat those runs. The same goes for `approximate_curvature` with
vertices that move along a boundary, for `full_gravity_method`, for `stability_test` on
surfaces with fixed or constrained vertices, for `twist` on refined curves, and for
`sq_torsion` on refined curves or on a torus. It also goes for the quadratic model with
surfaces in two dimensions, or with strings and gravity, unless you used
`convert_to_quantities`, and for energies with `incompleteEllipticF`, with `x[1]` in place of
`x`, or with a function of the coordinates.

### Threads (`-p`)

All fixed in `318cb46`, except the last.

| Problem | When |
|---|---|
| `hessian` took a different step, with no message | Any `-p`, even `-p1` |
| `recalc`, `g` and `hessian` gave wrong results that varied from run to run, because threads changed shared values at the same time. Energies were off by 10% or more | `-p2` and up |
| `hessian` crashed on `knotty.fe`, and with other knot energies | Any `-p` |
| `quadm.fe` hung or crashed | `-p2` and up |
| An error during a threaded calculation crashed or hung the program. It is now reported once, and the old surface is restored as in a serial run | Any `-p` |
| On Windows, two threads that finished together could both wake the main thread, which could then use results before they were ready. Found by reading the code; fixed in `d017053` | `-p2` and up |

### Crashes

| Problem | Commit |
|---|---|
| `squared_gradient on` followed by `recalc`, `g`, `hessian` or `hessian_seek`, or `G` in `hessian_menu` and then quitting | `3c509c7` |
| Squared gradient mode with `no_hessian_normal` vertices, or with `linear_metric on` | `3c509c7` |
| `approximate_curvature` on any surface with a fixed volume or quantity | `c11fce2` |
| `approximate_curvature` on string models with constraints | `c11fce2` |
| `approximate_curvature` on simplex models; now refused with ERROR 6100 | `c11fce2` |
| In the simplex model, `gauss_curvature_integral`, the `sq_mean_curvature` methods, `sphere_knot_energy`, `curvature_function`, `mean_curvature_integral`, `string_gravity`, `knot_local_thickness` and `curvature_binormal` crashed, and `dihedral_hooke` hung. Simplices have no facet-edges. These and the methods below are now refused with ERROR 6118 | `0d86603` |
| `square_curvature` in a simplex datafile, without `-q`; now refused with ERROR 6119 | `0d86603` |
| `facet_area` and other facet methods in a string model with faces; now refused with ERROR 5996. They cannot work there, because such a face has no surface | `5814ba6` |
| `g` in squared gradient mode stopped with ERROR 3004 if a volume or quantity was fixed. With `runge_kutta on` or optimizing parameters it could crash | `f234b43` |
| `full_gravity_method` without `convert_to_quantities`; it failed in some runs only | `1eccd4b` |
| `stress_integral` while loading, if its integrand used coordinates; now refused with ERROR 1784. The integrand is only a number, such as 11 or 33, that picks the stress component | `6507ef1` |
| `help`, when `doc/` is on `EVOLVERPATH` | `fdfd9d4` |
| Commands, functions, procedures or attribute formulas that call themselves without end used up all memory or the system's stack, and crashed. They now stop with ERROR 7772 | `b863dc3` |
| `O` or `o` on two films meeting along a wall line: endless refining and retrying overran a list in `two_split` (stack overflow) | `31c262c` |
| Popping a string vertex on a wall whose edges belong to no facet | `31c262c` |
| `print` or `dump` of a procedure containing `zoom` or `whereami` looped until memory ran out | `5fc6809` |
| `print` or `dump` of a procedure holding a not-yet-run `procedure` or `function` definition with arguments | `5fc6809` |
| `P 4` (triangle file) on a string model | `7cfce3f` |
| `dump`, `list` and `print` crashed on a vertex, edge, facet or body attribute of type `boundary_type`, `constraint_type`, `quantity_type` or `method_instance_type` that was never set, on a surface without boundaries, constraints and so on. It now prints as `none` | `caaa86f` |
| A datafile with `symmetry_group "flip_rotate"` and an odd `rotation_order` crashed while loading. It is now refused with ERROR 1618 | `b616727` |
| `set constraint N global` and `unset constraint N global` with N not a constraint crashed in a surface without constraints; with constraints they put every vertex on an unused constraint. Now refused with ERROR 1295 | `2d6bf72` |
| `linear_metric` in the simplex model crashed at step 1 of the Hessian, looking for facet-edges | `ef0bc0f` |
| Whole-array assignment between string and numeric arrays (`sa := rr`), numbers in a string array initializer (`sa := {1,2}`), and `print -ps[1]` crashed (now ERRORs 6136, 6137, 6138) | `3b1cc05` |
| A procedure whose body was only `tt := display_text(...)` lost its first arguments: defining it misaligned the stack, and printing it looped until killed | `3b1cc05` |

### Memory errors

| Problem | Commit |
|---|---|
| `stability_test` wrote outside its buffer on surfaces with fixed or constrained vertices, and usually crashed or hung | `007f966` |
| File names of about 1000 characters, long `EVOLVERPATH` entries, long `#include` names and long `help` keywords overflowed buffers. Names that cannot fit are now refused | `4c3b55d` |
| Reads just before a buffer: for any datafile name without a directory, and for empty command text | `4c3b55d`, `8282021` |
| `approximate_curvature` used more and more memory during a long `g` | `c11fce2` |
| Deleting a facet, as with `delete facet`, wrote past the end of an array on the stack. No wrong result is known | `8230dee` |
| With the symmetry group `genus2`, reading a point went past its coordinates, and the copy past the end of its array. Results were not affected | `eb0cf6f` |
| `facet_crosscut` without a torus or symmetry group used unset memory as the wrap of the new edge, which could damage the list of free edges | `d27e1e9` |
| In a datafile, an attribute with a formula and a name of more than 44 characters overflowed a buffer, before the definition was refused | `b531e41` |
| `geomview` with a datafile name of more than about 85 characters, and `geompipe` with a command of 100 or more, overflowed a buffer | `d5a215b` |
| The message for an internal error in freeing memory could use an unset string | `ac4aa46` |
| Two checks of edge attributes never took effect, because `!x & FLAG` was written for `!(x & FLAG)`: in vertex averaging of strings, and when a facet is given to a body. Neither affected results, and the second was not needed | `78823ee` |
| An error in nested command files overflowed a buffer when a file name was long, and crashed | `d8ab46f` |
| A phase file that did not start with the number of phases gave a table of arbitrary size, and phase numbers out of range were stored outside it | `d8ab46f` |
| `printf` and `errprintf` of a string variable used it as a format, so a `%s` in it read an argument that was not there | `d8ab46f` |
| Assigning a value that is not a plain number to all of an array attribute, with `set`, used an unset variable. Found by reading | `d8ab46f` |
| The bounding box of a surface in more than three dimensions was drawn with unset corners. Found by reading | `d8ab46f` |
| Many names that filled their buffer lacked an end. Found from compiler warnings | `d8ab46f` |
| On Linux, the painter algorithm (as in `postscript`) took the bytes it may use for a very large surface as the number of facets, and so asked for far too much memory | `a2a23c7` |
| Drawing such a surface in several sweeps, which the wrong limit had hidden, crashed or lost facets. It also gave up with ERROR 5532 if too many facets lay at one depth; it now uses more memory instead | `a2a23c7` |
| A dot product of rows of arrays, as in `a[1]*b[2]`, in the formula of an energy or constraint crashed when forces or the Hessian were calculated | `e703974` |
| The command history kept old commands with their end cut off, and `history` then read past the buffer. Only whole commands are kept, up to 7900 characters | `2241a35` |
| Deleting an edge in the simplex model overflowed a buffer if more than 100 facets met at a vertex. Found by reading | `b70752e` |
| With `star_finagling on`, deleting an edge could read past the end of its list of neighbors | `e965fa5` |
| An answer that is no number, to a command that asks for one such as `l` or `t`, read and wrote just outside an array | `e965fa5` |
| Popping a vertex on a constraint could overflow a buffer if more than 20 edges of one kind met there. Found by reading | `e965fa5` |
| `P 6` (OFF file) on a string model read and wrote past empty lists | `7cfce3f` |
| PostScript with a file name shorter than `.ps` read before the start of the name | `7cfce3f` |
| `hessian_menu` choice X accepted eigenvector 0, or a word, and read before the first vector | `ef0bc0f` |
| A boundary with a huge parameter count enlarged every vertex to it before being refused, running out of memory (internal error 2550) | `ef0bc0f` |
| Assigning a real array to an array of a smaller type (`uint`, `char` ...) wrote past its end | `3b1cc05` |
| `sa := sb` for string arrays copied the string pointers, so both arrays shared, and later freed, the same strings (now ERROR 6136) | `3b1cc05` |
| Assigning an item of a string array read `globals()` with the assignment operator as the index, past the end of the global table | `3b1cc05` |
| In the string model, unsetting the body of an edge in only one cell freed its facet-edge while the edge still pointed to it | `3b1cc05` |

### Samples

| Problem | Commit |
|---|---|
| `fe/crystal.fe` did not load on Linux, because it asked for `octa.wlf` and the file is named `OCTA.WLF` | `7fd67af` |

### Manual

| Problem | Commit |
|---|---|
| For `gap_energy`, the manual used only one end of the edge. It now has the formula that is used | `9ee56d2` |
| The manual said that `relaxed_elastic1` and `relaxed_elastic2` are eigenvalues. They are the energies of the facets stressed in one direction and in both | `9ee56d2` |
| For `simplex_vector_integral`, the manual did not say that the integrand is averaged over the vertices in more than two dimensions, and said that there is no Hessian | `9ee56d2` |
| For `simplex_k_vector_integral`, the manual said that there is a Hessian. There is one only in the Lagrange model; otherwise `hessian` stops with ERROR 1554 | `f34d197` |
| For `facet_general_hi_d_integral`, the manual listed the Lagrange model, which is refused with ERROR 3679, gave the last 2-vector component as x(N+N(N+1)/2) instead of x(N+N(N-1)/2), and had a stray parenthesis in its example | `b7775ef` |
| The manual said boundaries have content integrals like constraints, but did not say that they count with the opposite sign | `b7775ef` |
| The manual gave `screw_height` a default of 1; the code uses 4. It did not say which way `rotate` and `flip_rotate` turn (clockwise seen from +z) or `screw_angle` (counterclockwise) | `b616727` |
| The manual did not say that `metric_convert` is off by default, so that with a metric the force is used as the velocity unless it is switched on | `944444a` |
| The manual did not say that the energy and content integrands of one constraint or boundary must have the same number of components | `ab0e164` |

### Building

| Problem | Commit |
|---|---|
| `evalmore.c` did not compile with current gcc, because `sys/wait.h` was not included | `42fa1a0` |
| `painter.c` and `mindeg.c` did not compile as C23, the default in current gcc. The CMake build first selected gnu90 (`732aaed`); now all functions have prototypes and any standard from gnu90 to gnu23 works | `d8ab46f` |

## Checking and updating this list

`python3 tests/run.py` covers the fixed behavior, with and without threads; see
[tests/README.md](tests/README.md). Open issues, when there are any, are tested as known
failures.

When you find a bug, list it under "Open". When you fix it, move it to "Fixed" with its
commit and add a test.
