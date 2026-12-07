#!/usr/bin/env python3
"""Reproduce HLCA from the pinned H5AD, using primary R0 or all seven designs."""
import argparse
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=ROOT / "config/paths.json")
    parser.add_argument("--all", action="store_true", help="fit all seven specifications")
    parser.add_argument("--check", action="store_true", help="Compare finished model results with the paper")
    args = parser.parse_args()
    cfg = json.loads(args.config.read_text())
    work = ROOT / Path(cfg["work_dir"]).expanduser()
    raw = ROOT / Path(cfg["raw_h5ad"]).expanduser()
    lib = ROOT / Path(cfg["r_library"]).expanduser()
    if not (work / "SOFTWARE.json").is_file():
        parser.error("Install the pinned R dependencies and scRoPE first with scripts/install.py")
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1",
               R_LIBS_USER=str(lib), PYTHONDONTWRITEBYTECODE="1")
    config_args = ["--config", args.config.resolve()]
    mode_args = ["--all"] if args.all else []
    stages = []
    if not raw.is_file():
        stages.append(("download_data.py", config_args))
    stages.extend([("00_prepare_data.py", config_args), ("01_build_designs.R", config_args + mode_args),
                   ("02_fit.R", config_args + mode_args), ("03_summarize.R", config_args + mode_args)])
    if args.check:
        stages.append(("verify.py", ["--results", work / "results"] + mode_args))
    logs = work / "logs"
    logs.mkdir(parents=True, exist_ok=True)
    for name, options in stages:
        executable = ["Rscript", "--vanilla"] if name.endswith(".R") else [sys.executable]
        stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
        log = logs / f"{stamp}_{name}.log"
        print(f"Running {name} (log {log.name})", flush=True)
        with log.open("x") as stream:
            process = subprocess.run(executable + [ROOT / "scripts" / name] + options, cwd=ROOT, env=env,
                                     stdout=stream, stderr=subprocess.STDOUT)
        if process.returncode:
            sys.stderr.write(log.read_text(errors="replace")[-2500:])
            raise SystemExit(process.returncode)


if __name__ == "__main__":
    main()
