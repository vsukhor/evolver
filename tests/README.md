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
| `threads` | Every sample in `fe/` with `-p1,2,4,8` against the serial result |
| `tsan` | Seven samples with `-p4` under ThreadSanitizer |

To test other code, use `--src DIR` (another C source tree with the same file
names; also give it its own `--build-dir`) or `--binary FILE` (an existing
executable; `recovery` and `threads` only).

## Reading the results

- `FAIL`: a new problem. Exit status 1.
- `KNOWN`: a failure listed in `known_issues.json`. Does not affect the exit status.
- `FIXED`: a listed failure that now passes. Exit status 1 until you remove its entry,
  so that it cannot come back unnoticed.

Entries marked `intermittent` may pass or fail. **While `thread-races` is listed, the
suite cannot notice new races**, because any sample can be affected by the existing
ones. Remove that entry as soon as they are fixed.

## How the awkward parts work

- **Injected errors.** `fixtures/trap_cube.fe` has a negligible energy term containing
  `log(wall - dir*z)`. Setting `wall` just past the surface makes the next move fail. If
  the trap does not fire, the case fails instead of passing without testing anything.
- **Unstable cases.** Some steps amplify rounding error enormously, and threads add
  numbers in a different order. If a 1e-12 nudge changes the serial result, the threaded
  result is checked only for crashes, and the case is reported as skipped.
- **One worker.** `one_worker_matches_serial` uses `-p1`, where races are impossible, so
  a failure there is a logic error in the threaded code.

## Adding a case

Add a line to `TRAPPED` (a command that moves vertices) or `CONTEXTS` (an error in some
other setting) in `run.py`.
