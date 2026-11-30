#!/usr/bin/env python3
"""Compare the final state (rst_*.dat) of a SPECK run with a reference.

  compare.py [--rtol X] RUN_DIR REF_DIR     compare with REF_DIR/rst_*.dat.gz
  compare.py --check-only RUN_DIR           only check for NaN/Inf/negative values

Two values a (run) and b (reference) agree when
  |a - b| <= rtol * max(|a|, |b|) + atol,   atol = 1e-12 * (largest |b| in that column)
so that numerically empty bins do not trigger failures.  Standard library only.
"""
import glob
import gzip
import math
import os
import sys


def load(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as f:
        return [[float(x) for x in line.split()] for line in f if line.strip()]


def sanity(name, rows):
    bad = 0
    for row in rows:
        for v in row:
            if math.isnan(v) or math.isinf(v) or v < 0.0:
                bad += 1
    if bad:
        print(f"  {name}: {bad} NaN/Inf/negative value(s)")
    return bad == 0


def main():
    args = sys.argv[1:]
    rtol = 1e-6
    check_only = False
    while args and args[0].startswith("--"):
        if args[0] == "--rtol":
            rtol = float(args[1]); args = args[2:]
        elif args[0] == "--check-only":
            check_only = True; args = args[1:]
        else:
            sys.exit(__doc__)
    if len(args) != (1 if check_only else 2):
        sys.exit(__doc__)
    run_dir = args[0]
    ok = True

    run_files = sorted(glob.glob(os.path.join(run_dir, "rst_*.dat")))
    if not run_files:
        print(f"  no rst_*.dat in {run_dir}")
        return 1
    data = {os.path.basename(p): load(p) for p in run_files}
    for name, rows in data.items():
        ok &= sanity(name, rows)
    if check_only:
        return 0 if ok else 1

    ref_files = sorted(glob.glob(os.path.join(args[1], "rst_*.dat.gz")))
    if not ref_files:
        print(f"  no reference in {args[1]} (create it with run_regress.sh --update)")
        return 1
    for p in ref_files:
        name = os.path.basename(p)[:-3]
        ref = load(p)
        run = data.get(name)
        if run is None:
            print(f"  {name}: missing in run"); ok = False; continue
        if len(run) != len(ref) or any(len(a) != len(b) for a, b in zip(run, ref)):
            print(f"  {name}: shape differs from reference"); ok = False; continue
        ncol = len(ref[0])
        atol = [1e-12 * max(abs(r[j]) for r in ref) for j in range(ncol)]
        nbad = 0
        worst = (0.0, 0, 0, 0.0, 0.0)
        for i, (ra, rb) in enumerate(zip(run, ref)):
            for j, (a, b) in enumerate(zip(ra, rb)):
                d = abs(a - b)
                if not d <= rtol * max(abs(a), abs(b)) + atol[j]:   # also catches NaN
                    nbad += 1
                    rel = d / max(abs(a), abs(b), 1e-300)
                    if rel > worst[0] or math.isnan(rel):
                        worst = (rel, i + 1, j + 1, a, b)
        if nbad:
            ok = False
            print(f"  {name}: {nbad} value(s) differ; worst rel. diff {worst[0]:.3e} "
                  f"at line {worst[1]}, column {worst[2]} (run {worst[3]:.6e}, ref {worst[4]:.6e})")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
