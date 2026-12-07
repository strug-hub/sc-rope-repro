#!/usr/bin/env python3
"""Install the locked R dependencies and exact source tree of scRoPE."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--config", type=Path, default=ROOT / "config/paths.json")
    ap.add_argument("--archive", type=Path, help="existing pinned git archive, for offline installation")
    ap.add_argument("--use-installed-dependencies", action="store_true",
                    help="verify every package in the configured R library against renv.lock and skip dependency restore")
    args = ap.parse_args()
    config = json.loads(args.config.read_text())
    work = ROOT / Path(config["work_dir"]).expanduser()
    library = ROOT / Path(config["r_library"]).expanduser()
    release = json.loads((ROOT / "config/release.json").read_text())
    directory = work / "package"
    directory.mkdir(parents=True, exist_ok=True)
    archive = directory / "release.tar"
    if not archive.exists():
        with tempfile.TemporaryDirectory(dir=directory) as temporary:
            source_dir = Path(temporary) / "source"
            candidate = Path(temporary) / "release.tar"
            if args.archive:
                shutil.copyfile(args.archive, candidate)
            else:
                subprocess.run(["git", "clone", "--branch", release["tag"], "--depth", "1",
                                release["source_url"], str(source_dir)], check=True)
                commit = subprocess.check_output(["git", "-C", source_dir, "rev-parse", "HEAD"], text=True).strip()
                if commit != release["commit"]:
                    raise ValueError("scRoPE tag differs from the pinned commit")
                subprocess.run(["git", "-C", source_dir, "archive", "--format=tar", "--prefix=scRoPE/",
                                "--output", candidate, commit], check=True)
            if hashlib.sha256(candidate.read_bytes()).hexdigest() != release["source_sha256"]:
                raise ValueError("scRoPE source archive checksum mismatch")
            candidate.replace(archive)
    if hashlib.sha256(archive.read_bytes()).hexdigest() != release["source_sha256"]:
        raise ValueError("scRoPE source archive checksum mismatch")
    command = ["Rscript", "--vanilla", ROOT / "scripts/setup.R", "--config", args.config.resolve()]
    if args.use_installed_dependencies:
        command.append("--use-installed-dependencies")
    env = dict(os.environ, R_LIBS_USER=str(library))
    subprocess.run(command, check=True, cwd=ROOT, env=env)


if __name__ == "__main__":
    main()
