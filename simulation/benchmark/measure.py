"""Remeasure the four workloads with the original fitters, one R process per call."""
import argparse
import hashlib
import json
import os
import platform
import shutil
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
CODE = HERE / "code"
METHODS = ["JLN_PRIMARY", "CORRECTED_HL", "NEBULA_LN", "NEBULA_HL", "EDGER_QL"]
THREADS = ["VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS",
           "OMP_THREAD_LIMIT", "MKL_NUM_THREADS", "BLIS_NUM_THREADS", "RCPP_PARALLEL_NUM_THREADS"]


def schedule():
    orders = [("reference", "donors30", "cells40", "genes20"),
              ("cells40", "genes20", "reference", "donors30"),
              ("donors30", "reference", "genes20", "cells40")]
    base = []
    for panel, layouts in enumerate(orders, 1):
        for i, layout in enumerate(layouts):
            start = (panel + i - 1) % len(METHODS)
            for method in METHODS[start:] + METHODS[:start]:
                if (method, layout) != ("EDGER_QL", "genes20"):
                    base.append((panel, layout, method))
    return base + [(p, layout, "PGMM") for p, layout, m in base if m == "JLN_PRIMARY"]


def run(output, check):
    system = platform.system()
    if system not in ("Darwin", "Linux"):
        raise SystemExit("Fresh peak-memory measurements require macOS or Linux.")
    output = output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    env = {**os.environ, **dict.fromkeys(THREADS, "1")}
    if system == "Darwin":
        build = output / "build"
        build.mkdir()
        shutil.copyfile(CODE / "scrope_memory.c", build / "scrope_memory.c")
        subprocess.run(["R", "CMD", "SHLIB", "scrope_memory.c"], cwd=build, env=env, check=True)
        env["SCROPE_MEMORY_LIBRARY"] = str(build / "scrope_memory.so")
    manifest = json.loads((HERE / "panels/manifest.json").read_text())
    for p in (1, 2, 3):
        key = f"P{p}"
        panel = output / key
        config = HERE / "panels" / f"{key}-PGMM.rds"
        if hashlib.sha256(config.read_bytes()).hexdigest() != manifest[key]["pgmm_projection_sha256"]:
            raise ValueError(f"PGMM configuration checksum failed for {key}")
        rscript = ["Rscript", "--vanilla"]
        subprocess.run(rscript + [CODE / "prepare-inputs.R", str(p), panel], env=env, check=True)
        subprocess.run(rscript + [CODE / "draft-worker.R", "--check-input", panel], env=env, check=True)
        subprocess.run(rscript + [CODE / "pgmm-worker.R", "--check", str(p), "reference", panel, config],
                       env=env, check=True)
    if check:
        print("Three panels, all workload checksums and PGMM settings verified.")
        return
    results = output / "results"
    results.mkdir()
    for panel, layout, method in schedule():
        key = f"P{panel}"
        path = results / f"{key}-{layout}-{method}.json"
        print(path.stem, flush=True)
        if method == "PGMM":
            args = [CODE / "pgmm-worker.R", str(panel), layout, output / key,
                    HERE / "panels" / f"{key}-PGMM.rds", path]
        else:
            args = [CODE / "draft-worker.R", str(panel), layout, method, output / key, path]
        subprocess.run(["Rscript", "--vanilla", *args], env=env, check=True)
        record = json.loads(path.read_text())
        if record["status"] != "complete":
            raise SystemExit(f"{path.name} returned {record['status']}. See its measurement record.")
    print("Wrote 69 benchmark measurements.")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("output", type=Path, help="New directory for this run")
    cli.add_argument("--check", action="store_true", help="Prepare inputs and verify workers without timing fits")
    options = cli.parse_args()
    run(options.output, options.check)
