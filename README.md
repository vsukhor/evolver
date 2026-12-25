# Surface Evolver 2.70a, patched

[![CI](https://github.com/vsukhor/evolver/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/vsukhor/evolver/actions/workflows/ci.yml)
[![Systems: Linux, Windows](https://img.shields.io/badge/systems-Linux%20%7C%20Windows-blue)](#compilers-and-systems-checked)
[![gcc 11 to 16](https://img.shields.io/badge/gcc-11%20to%2016-blue)](#compilers-and-systems-checked)
[![clang 22](https://img.shields.io/badge/clang-22-blue)](#compilers-and-systems-checked)
[![Visual C++](https://img.shields.io/badge/Visual%20C%2B%2B-CI%20build-blue)](#compilers-and-systems-checked)

This is a patched copy of Ken Brakke's Surface Evolver. It is not an official release.

## The original program

The Surface Evolver is an interactive program for studying surfaces shaped by surface tension
and other energies, subject to constraints such as fixed volumes, walls and contact angles. You
describe a starting surface in a text datafile, and Evolver moves it toward minimal energy.
This masterpiece of coding cited in numerous publications has been very useful for studying soap films and foams, capillary surfaces, solder joints, grain growth and cell membranes.

It was written by Kenneth A. Brakke of Susquehanna University.

- **Home page:** <https://kenbrakke.com/evolver/evolver.html>
- **Original source (2.70):** [evolver-2.70.tar.gz](https://kenbrakke.com/evolver/downloads/evolver-2.70.tar.gz)
- **Manual:** [doc/evolver.htm](doc/evolver.htm) is the HTML version, with corrections.
  [manual270.pdf](manual270.pdf) is the original PDF.


## What is different here

This copy started from version 2.70a above, dated August 27, 2013. The first commit of this
repository holds the files of that archive unchanged, except for four it left out: `src/Makefile`,
`src/command.yac` and `src/datafile.lex` were added unchanged in later commits, and the man page
`evolver.1` is not included. The code here attempts to correct some of the bugs found in the
original version.
The datafile format and the commands are the same. The changes are corrections, not new
features. [KNOWN_ISSUES.md](KNOWN_ISSUES.md) lists every one with its commit, and the
limitations that remain.

### Results that required correction

- **Threads (`-p`).** Runs with `-p` could give wrong energies, forces and Hessian steps without
  any message, often differing from run to run. They now agree with serial runs, apart from
  rounding. **Repeat any results you computed with `-p` in the original.**
- **Forces that did not match the energy**, in many knot and curvature energies. Every quantity
  method was checked against the slope of its energy.
- **Hessians** of several quantity methods, such as `circle_willmore`, `SVK_elastic` and
  `neo_hookean`, were wrong or missing, so `hessian` took wrong steps. The Hessians of the
  methods are now tested against the change of their forces.
- **Surfaces on a torus.** Knot energies and other methods that compare pairs of elements were
  wrong where the surface crosses the edge of the cell.
- **Conversions.** `convert_to_quantities`, and changing between the linear, quadratic and
  Lagrange models, could change or lose parts of the energy, such as edge tensions and
  lengths measured with a metric.
- **Your own formulas** in energies and constraints. Forces or Hessians were wrong for some of
  them, such as those with `x[1]` in place of `x`, powers like `x**2.5` or `(x+2)^(-1)`,
  `incompleteEllipticF`, functions you define with `function`, or compound quantities such
  as `m1.value*m2.value`.
- **Commands on arrays and on the surface.** Array expressions such as `c += a*b` or
  `2*(a[1]*b)` could give wrong values, and `facet_merge` could join the wrong vertices.
- **The simplex model** had wrong forces, lost parts of the energy and crashed in several places.
- **Motion modes.** Squared gradient mode ignored fixed volumes, `runge_kutta` was no more
  accurate than ordinary steps, and `ackerman` gave no inertia.

### Values that are deliberately different

In the original code, the methods listed below were producing results differing from the correct ones by a constant factor or in their weighting, so their values produced from this repository do not compare directly with those of the original:

| Method | Change |
|---|---|
| `uniform_knot_energy`, `insulating_knot_energy` | 4 times smaller |
| `knot_thickness_p`, `knot_thickness_p2` | 2 and 4 times smaller; `knot_thickness_p2` also differs at branches |
| `knot_thickness2` | different for curves with branches |
| `facet_knot_energy` | different weighting |
| `facet_knot_energy_fix`, `bi_surface` | 9 times smaller; a different factor for simplex surfaces of other than two dimensions |
| Built-in curvature energy with `h_zero` | slightly different at vertices on constraints |

### Errors instead of wrong answers

Some combinations of  the original code never worked, but gave a number, crashed or hung. They now stop with an error message. Examples are knot energies in the quadratic model, `writhe` in the plane, curvature methods in the simplex model, and methods for curves in the plane used on curves in space. A datafile that loaded in the original may be refused
for this reason.

### Stability

- An error in the middle of `g`, `j` or `hessian` restores the surface instead of leaving it
  half moved.
- Many crashes, hangs and buffer overflows are fixed, including a crash in `help`.

### Building and testing

- A CMake build for Linux and Windows is included in addition to the original makefile.
- Regression tests in [tests/](tests/README.md), also run with memory and thread checkers.

### Compilers and systems checked

| System | Compiler | Checked |
|---|---|---|
| Linux (Ubuntu), x64 | gcc 11, 12, 13, 14, 15 and 16 | compiles without warnings |
| Linux (Ubuntu), x64 | the system's gcc | full tests, by GitHub Actions |
| Linux, x64 | clang 22 | compiles without warnings; not run |
| Windows, x64 | Visual C++ | build and short check, by GitHub Actions |

"Without warnings" means with `-Wall -Wextra -pedantic`. The gcc and clang versions were checked by
hand in December 2026. GitHub Actions uses its latest system images, so its compiler versions
change; the CI badge above shows the state of the last run. The short check,
[tests/smoke.py](tests/smoke.py), does not open the graphics window.

## Building

### With CMake

You need CMake 3.21 or later and:

- **Linux:** gcc, and the development files of OpenGL, GLU and GLUT (on Ubuntu, `freeglut3-dev`,
  `libgl-dev` and `libglu1-mesa-dev`).
- **Windows:** Visual C++, and freeglut from [vcpkg](https://vcpkg.io)
  (`vcpkg install freeglut:x64-windows`). Give the first command below
  `-DCMAKE_TOOLCHAIN_FILE=` with the path of `scripts/buildsystems/vcpkg.cmake` in vcpkg.

Then:

    cmake -S . -B build
    cmake --build build --config Release

Compiler warnings are treated as errors. If another compiler or version stops on one, add
`-DEVOLVER_WERROR=OFF` to the first command.

The program is `bin/evolver`. To try it from this directory:

    export EVOLVERPATH=$PWD/fe:$PWD/doc
    bin/evolver cube.fe

At the prompt, `g 10` takes ten steps, `r` refines the surface, `s` shows it and `q` quits.
After `s`, the prompt takes graphics commands until you enter `q`.

### With the original Makefile

[src/Makefile](src/Makefile) is the unchanged Makefile of the original 2.70 archive. Either edit it
for your system, as [README.unix.txt](README.unix.txt) explains, or give the settings on the
command line. For Linux:

    cd src
    make CC="gcc -O3" CFLAGS="-DLINUX -DOOGL -DPTHREADS" \
         GRAPH=glutgraph.o GRAPHLIB="-lGL -lGLU -lglut -lpthread"

This makes `src/evolver`. Do not use `make -j` for the first build, since the Makefile deletes old
object files while it runs. The message `[[: not found` is harmless.

### Tests

To run the tests (Python 3.9 or later):

    python3 tests/run.py

## Credits and terms

The Surface Evolver is the work of Ken Brakke; please credit the original.
This repository contains no license file. The sources include some code by other authors, with
its own notices.
