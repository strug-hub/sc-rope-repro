#!/usr/bin/env python3
import argparse
import os
import sys

import yaml
import scanpy as sc


def parse_args():
    p = argparse.ArgumentParser(description="Extract raw counts from input h5ad (adata.raw -> new h5ad)")
    p.add_argument("--config", required=True, help="Path to config/paths.yml")
    p.add_argument("--overwrite", action="store_true", help="Overwrite existing raw_counts_h5ad")
    return p.parse_args()


def main():
    args = parse_args()
    with open(args.config, "r", encoding="utf-8") as f:
        cfg = yaml.safe_load(f)

    in_path = cfg["raw_h5ad"]
    out_path = cfg["raw_counts_h5ad"]

    if not os.path.exists(in_path):
        raise FileNotFoundError(f"raw_h5ad not found: {in_path}")

    if os.path.exists(out_path) and not args.overwrite:
        print(f"Output exists, skipping (use --overwrite to replace): {out_path}")
        return

    print(f"Reading input: {in_path}")
    adata = sc.read_h5ad(in_path, backed=None)

    if adata.raw is None:
        raise RuntimeError("Input h5ad has no .raw slot; cannot extract raw counts")

    print("Building raw-count AnnData object")
    adata_raw = sc.AnnData(
        X=adata.raw.X.copy(),
        obs=adata.obs.copy(),
        var=adata.raw.var.copy(),
    )

    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    print(f"Writing output: {out_path}")
    adata_raw.write_h5ad(out_path)
    print("Done")


if __name__ == "__main__":
    try:
        main()
    except Exception as e:
        print(f"ERROR: {e}", file=sys.stderr)
        sys.exit(1)
