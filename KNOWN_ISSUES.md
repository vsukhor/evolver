# Known issues

Bugs found in this copy of Surface Evolver 2.70a, as of 2026-12-24.
Everything listed as fixed is fixed on `main`; the stock 2.70a release still has it.

**Most important:** results computed with `-p` (threads) before the fix listed under
"Threads" below can be wrong without any message, so repeat those runs. Runs without `-p`
were not affected.

## Open

Every quantity method was checked in two ways: that its forces match the slope of its
energy, and that a surface has the same value on a torus as in ordinary space. The faults
found that way are fixed. No other faults are known.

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
- **Recursion has a limit.** Functions and procedures with arguments may call each other
  100,000 deep. Commands that run themselves, and attribute formulas that use themselves, may
  go 800 deep, or 200 in a thread other than the main one. Beyond that comes ERROR 7772.
- **In squared gradient mode, `g` shows the area as 0**, since only the squared gradient is
  calculated. Turn the mode off and `recalc` to see it.
- **In squared gradient mode, `total_energy` can be larger than the value a seek prints.**
  With `hessian_normal on`, the seek ignores forces along the surface, while `recalc`
  includes them.

## Fixed

### Errors in the middle of a command

| Problem | Commit |
|---|---|
| An error during `g` or `hessian` left the vertices moved, and `total_energy` zero or out of date. A later `hessian` could crash. The old surface is now restored | `c672988` |
| The same for `j` | `2fbae4d` |

### Wrong results

| Problem | Commit |
|---|---|
| `longj` did not recalculate, so `total_energy` and other totals stayed out of date until the next `recalc` | `6ece24a` |
| The squared gradient ignored fixed volumes and quantities, so it did not reach zero at equilibrium (4.82 instead of about 0 on the cube). `hessian_seek`, and `S` in `hessian_menu`, minimized the wrong quantity in this mode, and wrong body pressures were stored | `7536c78` |
| The same remained where vertices can move along a boundary | `47c9cf8` |
| In the quadratic model, surfaces in two dimensions had a wrong area (1.03 instead of 2.01 on a test sheet) and `nan` forces | `f48b7d3` |
| In the quadratic model, strings with gravity had a wrong energy, total length and forces, as on `slidestr.fe` | `f48b7d3` |
| 41 methods meant only for the linear model, including most knot energies, also ran in the quadratic and Lagrange models, where they gave wrong values, wrong or `nan` forces, or hung. They are now refused there with ERROR 6102 | `9817333` |
| With an energy that works only in the linear model, such as `hooke_energy`, `linear` after `lagrange 3` stopped halfway, and every later command failed | `9817333` |
| After `convert_to_quantities`, or `lagrange 3` followed by `linear`, seven methods that use lengths of edges or areas of facets gave wrong values and forces, such as `uniform_knot_energy` (0 on a test curve), and four knot energy normalizers hung | `ffc0d89` |
| After `convert_to_quantities`, `total_length` and `total_area` could be too large with those methods, or with any energy quantity when using `-p` | `ffc0d89` |
| A `define` command with an error, such as an unknown name in an integrand, left a half-defined quantity or method instance. Using it crashed, later commands could print repeated values, and the name could not be defined again. Such a definition is now dropped as a whole | `fcfc9f1` |
| Setting the `modulus` of a method instance to 0 left its last value in the total energy | `d295a3a` |
| A `define constraint` or `define boundary` with an error left it half defined, and using it then crashed. Such a definition is now dropped as a whole, and an older one of the same name is kept | `8cb0dd1` |
| An extra attribute with a formula was refused in a datafile with ERROR 2099, also the examples in the manual, and a surface with such an attribute could not be loaded again after `dump` | `c542f70` |
| `print` of one such attribute, as in `print vertex[3].newx`, showed the value stored last, or 0, without using the formula | `8ab7cbb` |
| `binary_printf` with `%f` wrote wrong bytes in the byte order that the machine does not use, which is `big_endian` on PCs | `0f97ffc` |
| After `convert_to_quantities`, redefining a constraint without the energy it had gave WARNING 1253 at every evaluation | `6ca370d` |
| `set ... boundary` crashed for a boundary with an energy defined by a command, and after `convert_to_quantities` the energy was left out. Defining a boundary with an energy or content now converts to named quantities, as loading a datafile does | `ed0747c` |
| Deleting or weeding edges next to a boundary with content could reverse the sign of that content, so body volumes were wrong. Weeding `column.fe` gave a volume of -0.0002 instead of 0.0005 | `1aacbf4` |
| Content on a boundary was left out of body volumes, or gave ERROR 1566, if the boundary was defined or set by a command, and `unset` did not remove it | `23ee9d1` |
| `metric_edge_length` used stale edge vectors, so its value was 0 or wrong, and its forces were wrong, in every model. In the linear model `g` crashed. It now also works on the edges of soap films | `c89c434` |
| `metric_facet_area` crashed in four or more dimensions as soon as forces were needed | `c89c434` |
| With a `metric`, `total_length` and the length of every edge were 0 after `convert_to_quantities` and in the quadratic and Lagrange models, which also changed the steps of `g` | `1f12c93` |
| After converting, a quantity with the method `metric_facet_area` doubled `total_area` | `b078829` |
| With a `metric` or `conformal_metric`, edges with a tension crashed Evolver in soap films in the linear model | `07645e3` |
| With a `klein_metric`, the forces of edges ignored their tension in the linear model, though the energy did not. With `convert_to_quantities` they were right in strings | `e92b625` |
| In soap films, the tension of edges was left out of the energy after `convert_to_quantities` | `a0d6250` |
| In soap films, setting the tension of an edge to 1 was ignored, and so was adding 1 to the tension of an edge or facet | `c091543` |
| `unset` did not bring back the default tension of edges in strings, nor of edges and facets after `convert_to_quantities` | `2cd09fe` |
| In soap films, edges with a tension added string gravity to the energy when a body had a density | `315958a` |
| In the simplex model, quantities on facets were 0 in the linear model, so the energy was lost after `convert_to_quantities` | `8d50f30` |
| With a `conformal_metric`, the "Euclidean measure" printed by `i` was 0 for strings with `-p`, and too large after showing the area of facets | `603834b` |
| With a `conformal_metric`, lengths, `total_area` and facet areas were 0 or out of date after `convert_to_quantities` and in the quadratic and Lagrange models. `metric_edge_length` and `metric_facet_area` now also work with a `conformal_metric` | `6440cc7` |
| With a `klein_metric`, the same happened after `convert_to_quantities` | `c185038` |
| In soap films in the linear model, `hessian` and related commands ignored the tension of edges, so they moved the surface to a wrong place, with no message | `cacdaf8` |
| The linear simplex model ignored a `metric`, `conformal_metric` or `klein_metric` until the surface was converted, with no message | `f651a20` |
| With a `klein_metric`, the simplex model gave wrong areas for surfaces of more than two dimensions after converting. This is now refused with ERROR 6109 | `c5a4163` |
| The simplex model with a torus or another symmetry group, which the manual rules out, was accepted. Facets that cross the edge of the cell were measured as if there were no torus (0.36 instead of 1 for a flat sheet), and `lagrange` crashed. This is now refused with ERROR 6121 | `6e703a8` |
| In the simplex model, edges of more than two vertices lost their second vertex when the datafile was read, and were refined and dumped that way | `b9dd8a9` |
| Simplex models with edges could not be converted to the Lagrange model. ERROR 1369 left them half converted | `88b4ea6` |
| `edge_k_vector_integral` used the code for faces, so it crashed in models without faces, and elsewhere its values and forces were wrong. It had a Hessian only in the Lagrange model | `d14acb7` |
| With a `k_vector_order` other than the dimension of the elements, `edge_k_vector_integral` and `simplex_k_vector_integral` gave wrong values without a message, or could crash. This is now refused with ERROR 6111 | `53b86e2` |
| In the simplex model, raising the Lagrange order, as with `lagrange 3` after `lagrange 2`, crashed. Any change of the order also kept the lock that the graphics window waits for | `5fbfc06` |
| In the Lagrange simplex model, `hessian`, `hessian_seek` and `eigenprobe` crashed while `hessian_normal` was on, as it is by default | `423f528` |
| `quadratic` crashed in the simplex model, or gave a wrong energy. Simplices have no quadratic form. It is now refused with ERROR 6113 | `90df6e2` |
| In the simplex model, `sq_mean_curv_cyl`, `sq_gaussian_curv_cyl`, `levine_energy`, `star_gauss_curvature`, `sq_gauss_curvature`, the `star_*sq_mean_curvature` methods, `stokes2d` and the `sqcurve*_string` methods gave 0, since they need facet-edges. They are now refused with ERROR 6118 | `9ae563a` |
| Converting a simplex surface to the Lagrange model left the new points between fixed vertices free, so a fixed boundary moved away, with no message | `e0dd05a` |
| The same conversion left the new points off the constraints of the vertices around them | `01ed724` |
| `uniform_knot_energy`, also used by the keyword `insulating_knot_energy`, was 4 times too large, because it gave each vertex the whole length of its edges instead of half. Its forces did not match it. **Its values are now 4 times smaller than before** | `bb5a456` |
| `knot_thickness_p` and `knot_thickness_p2` had the same fault. **Their values are now 2 and 4 times smaller than before.** The forces of `knot_thickness_p` also ignored an effect at open ends | `e0d51f1` |
| `facet_knot_energy` weighted one vertex of each pair by the length of its edges instead of the area of its facets, and the other by all of that area instead of a third, so its value was wrong. Its forces did not match it, and were also wrong at borders and branches of the surface. **Its values are now different** | `20b9718` |
| `facet_knot_energy_fix` used whole instead of a third of the areas, and its forces did not match it. **Its values are now 9 times smaller than before** | `cbdd5a2` |
| `bi_surface` had the same fault. **Its values are now 9 times smaller than before.** In four or more dimensions, its forces were also wrong in all but the first three coordinates | `2330f95` |
| The manual said that `knot_power` sets the power of `facet_knot_energy` and `facet_knot_energy_fix`. It is `surface_knot_power`, with default 4 | `be5c9bc` |
| The forces of `proj_knot_energy` did not match its energy, because of a wrong exponent. Its energy was right | `9dd4c5f` |
| The forces of `proj_knot_energy` left out pairs of edges where one points straight at the middle of the other | `48c8fa1` |
| `proj_knot_energy` was `nan` for such pairs when `knot_power` was not an even number | `8a1b47a` |
| The forces of `eff_area_sq_mean_curvature` and `normal_sq_mean_curvature` did not match the energy at free edges of a surface. With `h_zero`, nor did those of `sq_mean_curvature`, also where more than two facets meet | `147b337` |
| The built-in curvature energies (`SQUARE_CURVATURE` and `mean_curvature_integral` at the top of a datafile) had the same fault with `effective_area`, `normal_curvature` or `h_zero` | `439a6e2` |
| With a vertex attribute `h_zero`, the forces of `normal_sq_mean_curvature` used the value of the wrong vertex, also on closed surfaces | `733d56a` |
| `g` never ended with these three methods if a vertex of a facet also had an edge without facets | `69df9f8` |
| With `boundary_curvature`, the forces of all curvature energies were wrong next to fixed vertices and boundaries | `9871954` |
| The three methods gave no forces to vertices on a parametric boundary, though they change the energy of their neighbors | `8833225` |
| The forces of `mean_curvature_integral` at the top of a datafile left out many edges if a vertex was exactly flat | `c7aff8d` |
| The forces of `mean_curvature_integral` at the top of a datafile were wrong with `normal_curvature` | `cdee289` |
| With `h_zero`, the built-in curvature energy was not projected to constraints as the manual says and as the named method does, and its forces did not match it. **Its values are now slightly different**, but only for vertices on constraints | `b798e00` |
| The forces of all curvature energies were wrong at vertices on curved constraints | `d6b93eb` |
| The forces of all curvature energies were wrong with `self_similar` | `c11fd77` |
| The forces of `knot_thickness_0` did not match its energy at branches of a curve or if there was a vertex without edges, because they assumed one or two edges at each vertex | `bb3fe25` |
| `knot_thickness_p` had the same fault | `011d449` |
| `knot_thickness_p2` had the same fault, was `nan` for curves with open ends, and used only two of the edges at a branch. It now uses all pairs of edges, and nothing at an open end. **Its values are now different** for curves with branches | `704b71e` |
| `knot_thickness2` was also `nan` for curves with open ends, and also used only two of the edges at a branch. **Its values are now different** for curves with branches | `fc588b4` |
| `ddd_gamma_sq` gave wrong values and forces on a torus where the curve crosses the edge of the cell (41.3 instead of 193.7 on a test curve) | `d18a0a3` |
| Methods that compare pairs of elements gave wrong values and forces on a torus where the surface crosses the edge of the cell: `knot_energy` and the other `..._knot_energy` methods, `bi_surface`, `johndust`, `charge_gradient`, `writhe`, `true_writhe`, `average_crossings`, `true_average_crossings` and the `knot_thickness` methods. `buck_knot_energy` could stop with ERROR 1543 | `372317b` |
| `circular_arc_length` used only x and y in the quadratic model, though the manual allows any dimension: a unit circle in a tilted plane had length 4.95. In space its `g` and `hessian` also wrote past the end of arrays on the stack | `c0f4e57` |
| `sq_mean_curvature` and `square_curvature` with `h_zero` or `self_similar` in two dimensions gave `nan`, or numbers that changed with unrelated parts of the datafile, because the normal of the surface was made from unset memory. A surface in the plane has no normal, so these are now refused with ERROR 6116 | `b31ed2f` |
| `effective_area` for a surface in two dimensions made squared mean curvature 0 or a number that changed with unrelated parts of the datafile, and stopped motion with "Zero area star" in named-quantity mode. `normal_curvature` in the datafile, which skipped the check of its command, gave `nan` or 0. Both need the normal of a surface, so both are now refused there, in the datafile with the errors of their commands; strings in the plane keep `effective_area` | `340b91c` |
| `effective_area` and `normal_curvature` did not change `square_curvature` after `convert_to_quantities` or with `-q` (4.61 instead of 4.76 on a test surface with `effective_area`). Named quantities now use `eff_area_sq_mean_curvature` or `normal_sq_mean_curvature`, also when the toggles change later | `2bc10eb` |
| `levine_energy` wrote past the end of arrays on the stack in its forces at a vertex with more than 10 neighbors, so forces there could be wrong (by 0.038 on a test surface). It also kept about 11 KB more memory after every evaluation of such a surface, and gave wrong values outside 3 dimensions, where it is now refused with ERROR 6117 | `b4c702b` |
| `g` in squared gradient mode searched in the wrong direction, so the squared gradient could go up instead of down | `1fa26e8` |
| `full_gravity_method` always gave 0, so it added no gravity to the energy. It now gives the same value as built-in gravity | `82c37e8` |
| `stability_test` could print wrong ratios, with no message, on surfaces with fixed or constrained vertices (1.0 instead of 4.53 on `quadm.fe`) | `0ed54de` |
| `true_writhe`, `writhe` and `twist` gave arbitrary values in the plane, because they use a third coordinate. They are now refused with ERROR 6101 unless the space has three dimensions | `fbc9fd0` |
| `twist` gave an arbitrary value or `nan` where neighboring edges lie in a line, as always after `r`. Such edges now count as one long edge | `acda266` |
| `sq_torsion` gave an arbitrary value or `nan` where neighboring marked edges lie in a line, as always after `r`, so `g` and the energy failed there. Such edges now count as one long edge, and the forces match | `9a05469` |
| `sq_torsion` gave wrong values and forces on a torus where the curve crosses the edge of the cell (5.49 instead of 10.08 on a test curve) | `9a05469` |
| `sq_torsion` outside three dimensions is now refused with ERROR 6101 | `9a05469` |
| With `approximate_curvature`, vertices on boundaries moved by the wrong amount | `02643f2` |
| In the simplex model, the forces of `facet_knot_energy`, `facet_knot_energy_fix` and `bi_surface` left out the change of areas, and those of `facet_knot_energy_fix` also the change of distances, so they did not match the energy | `90ff473` |
| In the simplex model, the same methods gave each vertex a third of its facets in every dimension, so values for surfaces of three dimensions were 16/9 times too large. **Their values are now different** for surfaces of other than two dimensions | `b32713f` |
| In the simplex model, `facet_knot_energy_fix` used only the first two vertices of each listed edge, so its value depended on which edges the datafile lists, and was 0 with none. It now uses every pair of vertices that share a facet, once. **Its values are now different** for most simplex surfaces | `5afa99f` |
| `ackerman` gave no inertia: declared before the other energies it did nothing, and declared after them nothing moved. Now forces become accelerations wherever it is declared, also with constraints, fixed volumes and `-p`, and velocities are restored if a step fails | `a3af752` |
| `bouzidi`, which is not in the manual, was only a framework that gave 1 for every facet and no force. It is now refused with ERROR 6120 | `881044d` |
| `runge_kutta` moved by the last of its four stages alone, so it was no more accurate than ordinary steps (0.909525 instead of 0.904837 on a test vertex). Optimizing parameters and `scale_scale` were not taken into account, and an error during a step left the scale at half. It is now of fourth order, also with constraints, boundaries, fixed volumes and `normal_motion`. **Motions with it are now different** | `35a6896` |
| `set name := value`, for a new name, defined a variable called `set`. For a variable that exists, use `name := value` | `58ff982` |
| Macros (`#define`) with names of 30 characters or more were never recognised. The first 63 characters now count | `58ff982` |
| Only the first 100 characters of `transform_expr` were kept, so a long expression was wrong in `print`, in dumps and when it was evaluated again. The limit is now 999 | `58ff982` |
| Choosing Metis ordering for `hessian` installed the MKL solver, in versions built with Metis | `58ff982` |
| Assigning to an attribute that holds an element or a pointer also ran the assignment for the types after it. Found by reading | `58ff982` |
| Three messages about an edge left out the first digit of its number | `58ff982` |
| Commands on whole arrays used the sizes of the wrong indices when some indices were given, so `c := 2*(a[1]*b)`, `c := a[1]+b[2]`, `c := 3*a[1]` and, for three or more remaining indices, `c[1] := a[1]` could give zeros or wrong values, or crash | `90c634c` |
| `c += a*b` for arrays, and the same with `-=`, `*=` and `/=`, added the factors instead of multiplying them, and wrote past the end of `c` | `90c634c` |
| Products of arrays with three or more indices could read unset pointers | `90c634c` |
| The dot product of integer arrays read them as real numbers | `90c634c` |
| An array product, sum or multiple assigned to an array with a different number of indices, or a product to one of a different size, gave part of the result or wrote past the end. These now stop with ERROR 7766 or 4530 | `90c634c` |
| A line of more than about 200 characters, typed or piped in at the prompt, was read in pieces, so a name or number at the join was cut in two: a syntax error or a wrong value. There is no limit now | `a489ab8` |
| The Hessian of a formula with a power other than a whole-number constant, as in `x**2.5`, `x^y` or `x^pp`, was wrong, so `hessian` converged slowly or not at all. Forces were right | `8db5e27` |
| Forces from `incompleteEllipticF` were wrong if its second argument depended on the coordinates | `8db5e27` |
| In the formula of an energy or constraint, `x[1]` was a component of the edge vector or facet normal for integrals over edges and facets, and never had derivatives. It is now the same as `x` | `8db5e27` |
| Forces and Hessians of a formula that calls a function with arguments used the wrong numbers for the rest of the formula | `8db5e27` |
| Forces and Hessians treated a function defined with `function` as a constant, so with arguments that depend on the coordinates, as in `fn1(x,y)`, the surface moved wrongly. The energy was right | `341d88f` |
| Forces of a formula with the power -1 of something that depends on the coordinates, as in `(x+2)^(-1)` or `x*(y+z)^-1`, had the wrong sign for that part, and its Hessian was wrong as well, so the surface moved wrongly. The energy was right, and `1/(x+2)` was not affected | `f39d5d0` |
| `facet_merge` could merge the wrong vertices with each other unless both facets had bodies, or a different vertex into one the facets share, which left a tangled surface | `c05f11c` |
| Popping a vertex in the corner of three constraints took it off the first one, even if an edge there was still on it. It now comes off one that no edge is on, or stays | `c05f11c` |
| Popping the end of a triple line in the corner of two constraints chose between them by an unset direction, so the same command could give different surfaces. The end now goes to the one the line is more perpendicular to | `f124ab2` |
| After an error in the formula of an attribute, automatic recalculation stayed off, so areas, volumes and energies were out of date after a change to the surface | `5fb3d69` |
| In the simplex model, deleting several facets in one command used outdated lists of the facets at each vertex, so the lists no longer matched the surface | `047812c` |
| In the simplex model, deleting a facet did not compare all its edges, nor all coordinates in more than three dimensions, so it could remove an edge that was not the shortest | `047812c` |
| In the simplex model, deleting an edge treated its second end as an ordinary vertex even if it was on a boundary. Found by reading | `047812c` |

If you used `squared_gradient on`, or `G` in `hessian_menu`, on a surface with a fixed
volume or quantity, repeat those runs. The same goes for `approximate_curvature` with
vertices that move along a boundary, for `full_gravity_method`, for `stability_test` on
surfaces with fixed or constrained vertices, for `twist` on refined curves, and for
`sq_torsion` on refined curves or on a torus. It also goes for the quadratic model with
surfaces in two dimensions, or with strings and gravity, unless you used
`convert_to_quantities`, and for energies with `incompleteEllipticF`, with `x[1]` in place of
`x`, or with a function of the coordinates.

### Threads (`-p`)

All fixed in `be8e2c4`, except the last.

| Problem | When |
|---|---|
| `hessian` took a different step, with no message | Any `-p`, even `-p1` |
| `recalc`, `g` and `hessian` gave wrong results that varied from run to run, because threads changed shared values at the same time. Energies were off by 10% or more | `-p2` and up |
| `hessian` crashed on `knotty.fe`, and with other knot energies | Any `-p` |
| `quadm.fe` hung or crashed | `-p2` and up |
| An error during a threaded calculation crashed or hung the program. It is now reported once, and the old surface is restored as in a serial run | Any `-p` |
| On Windows, two threads that finished together could both wake the main thread, which could then use results before they were ready. Found by reading the code; fixed in `318f74c` | `-p2` and up |

### Crashes

| Problem | Commit |
|---|---|
| `squared_gradient on` followed by `recalc`, `g`, `hessian` or `hessian_seek`, or `G` in `hessian_menu` and then quitting | `edc1756` |
| Squared gradient mode with `no_hessian_normal` vertices, or with `linear_metric on` | `edc1756` |
| `approximate_curvature` on any surface with a fixed volume or quantity | `02643f2` |
| `approximate_curvature` on string models with constraints | `02643f2` |
| `approximate_curvature` on simplex models; now refused with ERROR 6100 | `02643f2` |
| In the simplex model, `gauss_curvature_integral`, the `sq_mean_curvature` methods, `sphere_knot_energy`, `curvature_function`, `mean_curvature_integral`, `string_gravity`, `knot_local_thickness` and `curvature_binormal` crashed, and `dihedral_hooke` hung. Simplices have no facet-edges. These and the methods below are now refused with ERROR 6118 | `9ae563a` |
| `square_curvature` in a simplex datafile, without `-q`; now refused with ERROR 6119 | `9ae563a` |
| `facet_area` and other facet methods in a string model with faces; now refused with ERROR 5996. They cannot work there, because such a face has no surface | `5271499` |
| `g` in squared gradient mode stopped with ERROR 3004 if a volume or quantity was fixed. With `runge_kutta on` or optimizing parameters it could crash | `1fa26e8` |
| `full_gravity_method` without `convert_to_quantities`; it failed in some runs only | `82c37e8` |
| `stress_integral` while loading, if its integrand used coordinates; now refused with ERROR 1784. The integrand is only a number, such as 11 or 33, that picks the stress component | `2a2db43` |
| `help`, when `doc/` is on `EVOLVERPATH` | `d0e7e18` |
| Commands, functions, procedures or attribute formulas that call themselves without end used up all memory or the system's stack, and crashed. They now stop with ERROR 7772 | `5fb3d69` |

### Memory errors

| Problem | Commit |
|---|---|
| `stability_test` wrote outside its buffer on surfaces with fixed or constrained vertices, and usually crashed or hung | `0ed54de` |
| File names of about 1000 characters, long `EVOLVERPATH` entries, long `#include` names and long `help` keywords overflowed buffers. Names that cannot fit are now refused | `ea4ae92` |
| Reads just before a buffer: for any datafile name without a directory, and for empty command text | `ea4ae92`, `555a952` |
| `approximate_curvature` used more and more memory during a long `g` | `02643f2` |
| Deleting a facet, as with `delete facet`, wrote past the end of an array on the stack. No wrong result is known | `ebe5261` |
| With the symmetry group `genus2`, reading a point went past its coordinates, and the copy past the end of its array. Results were not affected | `c9522f1` |
| `facet_crosscut` without a torus or symmetry group used unset memory as the wrap of the new edge, which could damage the list of free edges | `c6ea611` |
| In a datafile, an attribute with a formula and a name of more than 44 characters overflowed a buffer, before the definition was refused | `4231a04` |
| `geomview` with a datafile name of more than about 85 characters, and `geompipe` with a command of 100 or more, overflowed a buffer | `cbe4a24` |
| The message for an internal error in freeing memory could use an unset string | `bc3ad32` |
| Two checks of edge attributes never took effect, because `!x & FLAG` was written for `!(x & FLAG)`: in vertex averaging of strings, and when a facet is given to a body. Neither affected results, and the second was not needed | `44d6c73` |
| An error in nested command files overflowed a buffer when a file name was long, and crashed | `58ff982` |
| A phase file that did not start with the number of phases gave a table of arbitrary size, and phase numbers out of range were stored outside it | `58ff982` |
| `printf` and `errprintf` of a string variable used it as a format, so a `%s` in it read an argument that was not there | `58ff982` |
| Assigning a value that is not a plain number to all of an array attribute, with `set`, used an unset variable. Found by reading | `58ff982` |
| The bounding box of a surface in more than three dimensions was drawn with unset corners. Found by reading | `58ff982` |
| Many names that filled their buffer lacked an end. Found from compiler warnings | `58ff982` |
| On Linux, the painter algorithm (as in `postscript`) took the bytes it may use for a very large surface as the number of facets, and so asked for far too much memory | `d1f3493` |
| Drawing such a surface in several sweeps, which the wrong limit had hidden, crashed or lost facets. It also gave up with ERROR 5532 if too many facets lay at one depth; it now uses more memory instead | `d1f3493` |
| A dot product of rows of arrays, as in `a[1]*b[2]`, in the formula of an energy or constraint crashed when forces or the Hessian were calculated | `90c634c` |
| The command history kept old commands with their end cut off, and `history` then read past the buffer. Only whole commands are kept, up to 7900 characters | `a489ab8` |
| Deleting an edge in the simplex model overflowed a buffer if more than 100 facets met at a vertex. Found by reading | `047812c` |
| With `star_finagling on`, deleting an edge could read past the end of its list of neighbors | `c05f11c` |
| An answer that is no number, to a command that asks for one such as `l` or `t`, read and wrote just outside an array | `c05f11c` |
| Popping a vertex on a constraint could overflow a buffer if more than 20 edges of one kind met there. Found by reading | `c05f11c` |

### Samples

| Problem | Commit |
|---|---|
| `fe/crystal.fe` did not load on Linux, because it asked for `octa.wlf` and the file is named `OCTA.WLF` | `5a0bef7` |

### Manual

| Problem | Commit |
|---|---|
| For `gap_energy`, the manual used only one end of the edge. It now has the formula that is used | `8c4db0e` |
| The manual said that `relaxed_elastic1` and `relaxed_elastic2` are eigenvalues. They are the energies of the facets stressed in one direction and in both | `8c4db0e` |
| For `simplex_vector_integral`, the manual did not say that the integrand is averaged over the vertices in more than two dimensions, and said that there is no Hessian | `8c4db0e` |

### Building

| Problem | Commit |
|---|---|
| `evalmore.c` did not compile with current gcc, because `sys/wait.h` was not included | `42fa1a0` |
| `painter.c` and `mindeg.c` did not compile as C23, the default in current gcc. The CMake build first selected gnu90 (`732aaed`); now all functions have prototypes and any standard from gnu90 to gnu23 works | `58ff982` |

## Checking and updating this list

`python3 tests/run.py` covers the fixed behavior, with and without threads; see
[tests/README.md](tests/README.md). The open issues have no test yet.

When you find a bug, list it under "Open". When you fix it, move it to "Fixed" with its
commit and add a test.
