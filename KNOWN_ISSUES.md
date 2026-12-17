# Known issues

Bugs found in this copy of Surface Evolver 2.70a, as of 2026-12-17.
Everything listed as fixed is fixed on `main`; the stock 2.70a release still has it.

**Most important:** results computed with `-p` (threads) before the fix listed under
"Threads" below can be wrong without any message, so repeat those runs. Runs without `-p`
were not affected.

## Open

None at present.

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
- **The Windows version of the threading code has not been built or tested** since the fix
  below.
- **`full_gravity_method` comes on top of built-in gravity.** Bodies with a density already
  have gravity, so using the method as an energy as well counts it twice.
- **`approximate_curvature` needs much smaller steps** than the default mode, as the
  manual explains. Let Evolver choose the scale; a fixed one such as `m 0.02` can make the
  surface blow up.
- **`approximate_curvature` works only with the linear model**, and only for strings and
  soap films. Other models give ERROR 2088 or 6100.
- **`g` in squared gradient mode needs a Hessian** for every energy in use, and stops with
  an error if there is none, as for gap energy. It also converges slowly: use it to get
  near, then `hessian_seek`.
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
| `g` in squared gradient mode searched in the wrong direction, so the squared gradient could go up instead of down | `1fa26e8` |
| `full_gravity_method` always gave 0, so it added no gravity to the energy. It now gives the same value as built-in gravity | `82c37e8` |
| `stability_test` could print wrong ratios, with no message, on surfaces with fixed or constrained vertices (1.0 instead of 4.53 on `quadm.fe`) | `0ed54de` |
| `true_writhe`, `writhe` and `twist` gave arbitrary values in the plane, because they use a third coordinate. They are now refused with ERROR 6101 unless the space has three dimensions | `fbc9fd0` |
| `twist` gave an arbitrary value or `nan` where neighboring edges lie in a line, as always after `r`. Such edges now count as one long edge | `acda266` |
| `sq_torsion` gave an arbitrary value or `nan` where neighboring marked edges lie in a line, as always after `r`, so `g` and the energy failed there. Such edges now count as one long edge, and the forces match | "Fix sq_torsion on straight stretches and on a torus" |
| `sq_torsion` gave wrong values and forces on a torus where the curve crosses the edge of the cell (5.49 instead of 10.08 on a test curve) | "Fix sq_torsion on straight stretches and on a torus" |
| `sq_torsion` outside three dimensions is now refused with ERROR 6101 | "Fix sq_torsion on straight stretches and on a torus" |
| With `approximate_curvature`, vertices on boundaries moved by the wrong amount | `02643f2` |

If you used `squared_gradient on`, or `G` in `hessian_menu`, on a surface with a fixed
volume or quantity, repeat those runs. The same goes for `approximate_curvature` with
vertices that move along a boundary, for `full_gravity_method`, for `stability_test` on
surfaces with fixed or constrained vertices, for `twist` on refined curves, and for
`sq_torsion` on refined curves or on a torus.

### Threads (`-p`)

All fixed in `be8e2c4`.

| Problem | When |
|---|---|
| `hessian` took a different step, with no message | Any `-p`, even `-p1` |
| `recalc`, `g` and `hessian` gave wrong results that varied from run to run, because threads changed shared values at the same time. Energies were off by 10% or more | `-p2` and up |
| `hessian` crashed on `knotty.fe`, and with other knot energies | Any `-p` |
| `quadm.fe` hung or crashed | `-p2` and up |
| An error during a threaded calculation crashed or hung the program. It is now reported once, and the old surface is restored as in a serial run | Any `-p` |

### Crashes

| Problem | Commit |
|---|---|
| `squared_gradient on` followed by `recalc`, `g`, `hessian` or `hessian_seek`, or `G` in `hessian_menu` and then quitting | `edc1756` |
| Squared gradient mode with `no_hessian_normal` vertices, or with `linear_metric on` | `edc1756` |
| `approximate_curvature` on any surface with a fixed volume or quantity | `02643f2` |
| `approximate_curvature` on string models with constraints | `02643f2` |
| `approximate_curvature` on simplex models; now refused with ERROR 6100 | `02643f2` |
| `facet_area` and other facet methods in a string model with faces; now refused with ERROR 5996. They cannot work there, because such a face has no surface | `5271499` |
| `g` in squared gradient mode stopped with ERROR 3004 if a volume or quantity was fixed. With `runge_kutta on` or optimizing parameters it could crash | `1fa26e8` |
| `full_gravity_method` without `convert_to_quantities`; it failed in some runs only | `82c37e8` |
| `stress_integral` while loading, if its integrand used coordinates; now refused with ERROR 1784. The integrand is only a number, such as 11 or 33, that picks the stress component | `2a2db43` |
| `help`, when `doc/` is on `EVOLVERPATH` | `d0e7e18` |

### Memory errors

| Problem | Commit |
|---|---|
| `stability_test` wrote outside its buffer on surfaces with fixed or constrained vertices, and usually crashed or hung | `0ed54de` |
| File names of about 1000 characters, long `EVOLVERPATH` entries, long `#include` names and long `help` keywords overflowed buffers. Names that cannot fit are now refused | `ea4ae92` |
| Reads just before a buffer: for any datafile name without a directory, and for empty command text | `ea4ae92`, `555a952` |
| `approximate_curvature` used more and more memory during a long `g` | `02643f2` |

### Samples

| Problem | Commit |
|---|---|
| `fe/crystal.fe` did not load on Linux, because it asked for `octa.wlf` and the file is named `OCTA.WLF` | `5a0bef7` |

### Building

| Problem | Commit |
|---|---|
| `evalmore.c` did not compile with current gcc, because `sys/wait.h` was not included | `42fa1a0` |
| `painter.c` and `mindeg.c` do not compile as C23, the default in current gcc. The CMake build selects gnu90; if you compile another way, add `-std=gnu90` | `732aaed` |

## Checking and updating this list

`python3 tests/run.py` covers the fixed behavior, with and without threads; see
[tests/README.md](tests/README.md).

When you find a bug, list it under "Open". When you fix it, move it to "Fixed" with its
commit and add a test.
