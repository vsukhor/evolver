#!/usr/bin/env python3
"""Short check that an evolver executable works: python3 tests/smoke.py bin/evolver

Unlike run.py, this needs no compiler and also runs on Windows and macOS. It does not open
the graphics window.
"""
import os, re, subprocess, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SHOW = ('printf "@@ %.15g %.15g\\n",total_energy,sum(body,volume)\n')
TOLERANCE = 1e-6  # compilers round differently, and the steps carry that along
CASES = {  # name: (datafile, commands, energy, volume)
    "linear": ("cube.fe", "r\nr\ng 20\nhessian\nhessian\nhessian\n", 4.86457350467, 1),
    "quadratic": ("cube.fe", "r\nquadratic\ng 20\nhessian\nhessian\nhessian\n", 4.83936771999, 1),
    "quantities": ("cube.fe", "convert_to_quantities\nr\nr\ng 20\nhessian\nhessian\nhessian\n", 4.86457350467, 1),
    "contact line": ("mound.fe", "r\ng 20\nhessian\nhessian\nhessian\n", 3.88570649000, 1),
}


def evolve(exe, args, datafile, commands):
    env = dict(os.environ, EVOLVERPATH=str(ROOT / "fe"))
    r = subprocess.run([exe, *args, datafile], input=commands + SHOW + "q\nq\n", text=True,
                       errors="replace", stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                       cwd=ROOT / "fe", env=env, timeout=120)
    m = re.search(r"@@ (\S+) (\S+)", r.stdout)
    if r.returncode or not m or re.search(r"\bERROR\b", r.stdout):
        sys.exit(f"{datafile} {args}: exit status {r.returncode}\n{r.stdout[-3000:]}")
    return float(m[1]), float(m[2])


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    exe, bad = str(Path(sys.argv[1]).resolve()), 0
    for name, (datafile, commands, energy, volume) in CASES.items():
        for threads in (None, 1, 2, 4):
            e, v = evolve(exe, [f"-p{threads}"] if threads else [], datafile, commands)
            ok = abs(e - energy) < TOLERANCE and abs(v - volume) < TOLERANCE
            bad += not ok
            print(f"{'ok  ' if ok else 'FAIL'} {name}, {f'-p{threads}' if threads else 'serial'}: "
                  f"energy {e:.12g}, volume {v:.12g}")
            if not ok:
                print(f"     expected energy {energy:.12g}, volume {volume:.12g}")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
