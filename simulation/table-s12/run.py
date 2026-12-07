"""Generate all 500 datasets, fit JLN, report and check Table S12."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import subprocess
import time

ROOT = Path(__file__).resolve().parent
THREAD_LIMITS = dict.fromkeys(("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                               "VECLIB_MAXIMUM_THREADS", "RCPP_PARALLEL_NUM_THREADS",
                               "BLIS_NUM_THREADS"), "1")


def main():
    parser = argparse.ArgumentParser(__doc__)
    parser.add_argument("output", type=Path, help="new directory for the 500 fits and table")
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--check", action="store_true", help="Compare finished outputs with the paper")
    args = parser.parse_args()
    if not 1 <= args.workers <= 500:
        parser.error("workers must be between 1 and 500")
    output = args.output.expanduser().resolve()
    output.mkdir(parents=True, exist_ok=False)
    records = output / "fits"
    records.mkdir()
    env = {**os.environ, **THREAD_LIMITS}

    def run_r(script, *arguments):
        subprocess.run(["Rscript", "--vanilla", script, *map(str, arguments)], cwd=ROOT,
                       env=env, check=True)

    run_r("verify-versions.R")
    start = time.monotonic()
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        # A fresh R process consumes separate generation and fit streams for each replicate.
        for n, _ in enumerate(pool.map(lambda i: run_r("replicate.R", i, records),
                                       range(1, 501)), start=1):
            if n % 50 == 0:
                print(f"{n}/500 fits completed ({time.monotonic() - start:.0f} s)", flush=True)
    run_r("report.R", output)
    if args.check:
        run_r("compare.R", output)


if __name__ == "__main__":
    main()
