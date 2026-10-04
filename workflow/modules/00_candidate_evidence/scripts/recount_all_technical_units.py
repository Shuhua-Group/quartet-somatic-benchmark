#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

from common import read_tsv, sha256


def reusable(marker: Path, output: Path, qc: Path,
             expected_hashes: dict[str, str]) -> bool:
    if not (marker.is_file() and output.is_file() and output.stat().st_size > 0
            and qc.is_file() and qc.stat().st_size > 0):
        return False
    try:
        payload = json.loads(marker.read_text())
    except (OSError, ValueError, TypeError):
        return False
    return all(payload.get(key) == value for key, value in expected_hashes.items())


def main() -> None:
    parser = argparse.ArgumentParser(description="Restartable driver for all formal technical-unit recounts")
    parser.add_argument("--config", required=True)
    parser.add_argument("--dataset-manifest", required=True)
    parser.add_argument("--unit-manifest", required=True)
    parser.add_argument("--candidates", required=True)
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--include-audit", action="store_true")
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    script = Path(__file__).with_name("count_technical_unit_evidence.py")
    datasets = [row for row in read_tsv(args.dataset_manifest)
                if row["formal"] == "1" or args.include_audit]
    expected_hashes = {
        "candidate_sha256": sha256(args.candidates),
        "dataset_manifest_sha256": sha256(args.dataset_manifest),
        "unit_manifest_sha256": sha256(args.unit_manifest),
    }
    for index, row in enumerate(datasets, 1):
        dataset = row["dataset_id"]
        output = outdir / f"{dataset}.technical_units.tsv.gz"
        qc = outdir / f"{dataset}.qc.tsv"
        marker = outdir / f"{dataset}.complete.json"
        if reusable(marker, output, qc, expected_hashes) and not args.force:
            print(f"[{index}/{len(datasets)}] REUSE {dataset}", flush=True)
            continue
        print(f"[{index}/{len(datasets)}] RECOUNT {dataset}", flush=True)
        command = [
            sys.executable, str(script), "--config", args.config,
            "--dataset-manifest", args.dataset_manifest,
            "--unit-manifest", args.unit_manifest, "--candidates", args.candidates,
            "--dataset-id", dataset, "--output", str(output),
            "--qc-output", str(qc), "--complete-marker", str(marker),
        ]
        subprocess.run(command, check=True)
    print(f"technical-unit recount complete: {len(datasets)} datasets")


if __name__ == "__main__":
    main()
