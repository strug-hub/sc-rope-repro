#!/usr/bin/env python3
"""Fetch the pinned public HLCA snapshot and verify its full checksum."""
import argparse
import hashlib
from http.client import IncompleteRead
import json
import os
from pathlib import Path
import tempfile
import time
from urllib.error import HTTPError, URLError
from urllib.request import urlopen

ROOT = Path(__file__).resolve().parents[1]
CHUNK = 16 * 1024 * 1024


def verify(path, source):
    if path.stat().st_size != source["size_bytes"]:
        raise ValueError("Unexpected snapshot size")
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(CHUNK), b""):
            digest.update(chunk)
    if digest.hexdigest() != source["sha256"]:
        raise ValueError("Unexpected snapshot checksum")


def fetch(path, source):
    path.parent.mkdir(parents=True, exist_ok=True)
    for attempt in range(1, 4):
        with tempfile.NamedTemporaryFile(dir=path.parent, prefix=f".{path.name}.",
                                         suffix=".partial", delete=False) as stream:
            partial = Path(stream.name)
        try:
            print(f"Downloading {source['size_bytes']:,} bytes (attempt {attempt}/3).", flush=True)
            with urlopen(source["snapshot_url"], timeout=120) as response, partial.open("wb") as stream:
                for chunk in iter(lambda: response.read(CHUNK), b""):
                    stream.write(chunk)
            received = partial.stat().st_size
            if received < source["size_bytes"]:
                raise IncompleteRead(b"", source["size_bytes"] - received)
            verify(partial, source)
            try:
                # Exclusive publication also handles two concurrent downloads.
                os.link(partial, path)
            except FileExistsError:
                verify(path, source)
            return
        except (HTTPError, URLError, IncompleteRead, ConnectionError, TimeoutError) as exc:
            if attempt == 3 or isinstance(exc, HTTPError) and exc.code < 500 and exc.code != 429:
                raise
            time.sleep(2 ** attempt)
        finally:
            partial.unlink(missing_ok=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=ROOT / "config/paths.json")
    parser.add_argument("--verify-only", action="store_true")
    args = parser.parse_args()
    cfg = json.loads(args.config.read_text())
    source = json.loads((ROOT / "config/data_source.json").read_text())
    path = ROOT / Path(cfg["raw_h5ad"]).expanduser()
    if path.is_file():
        verify(path, source)
        print("Verified existing public snapshot.")
    elif args.verify_only:
        raise SystemExit("Input file is absent.")
    else:
        fetch(path, source)
        print("Verified complete download.")


if __name__ == "__main__":
    main()
