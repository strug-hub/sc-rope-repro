"""Run the registered simulation cases in chunks, with resumable local outputs."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def identity():
    h = hashlib.sha256()
    files = sorted((ROOT/"R").glob("*.R")) + [ROOT/"scripts/simulate.R", ROOT/"scripts/summarize-study.R"]
    files += sorted(p for p in (ROOT/"design").rglob("*") if p.is_file())
    for p in files:
        h.update(p.relative_to(ROOT).as_posix().encode())
        h.update(hashlib.sha256(p.read_bytes()).digest())
    return h.hexdigest()


def run():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--case", action="append", help="Repeat to select cases. Default is the complete catalog.")
    parser.add_argument("--chunk", type=int, default=100, help="Replicates per output directory")
    parser.add_argument("--limit", type=int, help="First N replicates per case for a pilot")
    args = parser.parse_args()
    with (ROOT/"design/scenarios.csv").open(newline="") as stream:
        cases = list(csv.DictReader(stream))
    if args.case:
        unknown = set(args.case) - {v["case_id"] for v in cases}
        if unknown:
            parser.error("Unknown case: " + ", ".join(sorted(unknown)))
        cases = [v for v in cases if v["case_id"] in args.case]
    if args.chunk<1 or (args.limit is not None and args.limit<1):
        parser.error("Chunk and limit must be positive")
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    spec = {"code_and_design_sha256": identity(), "chunk": args.chunk, "limit": args.limit,
            "cases": [c["case_id"] for c in cases]}
    manifest = out/"run.json"
    if manifest.exists():
        if json.loads(manifest.read_text()) != spec:
            parser.error("The run settings or source changed. Choose a new output directory.")
    elif any(out.iterdir()):
        parser.error("Choose an empty directory or an existing run")
    else:
        with manifest.open("x") as f:
            json.dump(spec, f, indent=2)
    env = {**os.environ, **dict.fromkeys(("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"), "1")}
    for case in cases:
        case_id = case["case_id"]
        start, end = int(case["first"]), int(case["last"])
        if args.limit:
            end = min(end,start+args.limit-1)
        for first in range(start, end+1, args.chunk):
            last = min(first+args.chunk-1,end)
            name = f"{case_id}.{first:05d}-{last:05d}"
            dest = out/name
            if (dest/"summary.csv").is_file() and (dest/"session-info.txt").is_file():
                continue
            with tempfile.TemporaryDirectory(dir=out, prefix=".partial-") as part:
                work = Path(part)/"result"
                subprocess.run(["Rscript","--vanilla",ROOT/"scripts/simulate.R",case_id,
                                str(first),str(last),work],check=True,env=env)
                work.rename(dest)
    if not (out/"analysis").exists():
        with tempfile.TemporaryDirectory(dir=out, prefix=".analysis-") as part:
            tables = Path(part)/"tables"
            subprocess.run(["Rscript","--vanilla",ROOT/"scripts/summarize-study.R",out,tables],
                           check=True,env=env)
            tables.rename(out/"analysis")
    print("Completed all selected chunks and pooled the fresh fits in analysis/.")


if __name__ == "__main__":
    run()
