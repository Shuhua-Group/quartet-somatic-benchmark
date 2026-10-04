#!/usr/bin/env python3
from __future__ import annotations

import csv
import glob
import gzip
import hashlib
import json
import os
import re
import subprocess
import sys
from functools import lru_cache
from pathlib import Path
from typing import Any, Iterable

try:
    import yaml
except ImportError:  # Functions that do not parse YAML remain testable.
    yaml = None
from scipy.stats import beta


def expand_value(value: Any) -> Any:
    if isinstance(value, str):
        return os.path.expanduser(os.path.expandvars(value))
    if isinstance(value, list):
        return [expand_value(x) for x in value]
    if isinstance(value, dict):
        return {k: expand_value(v) for k, v in value.items()}
    return value


def load_config(path: str | Path) -> dict[str, Any]:
    if yaml is None:
        raise RuntimeError("PyYAML is required to load the scientific contract")
    with open(path) as handle:
        config = yaml.safe_load(handle)
    return expand_value(config)


def read_tsv(path: str | Path) -> list[dict[str, str]]:
    # TSV inputs may be plain text or gzip-compressed.  Use the same
    # suffix-aware opener as the streaming readers/writers so callers do not
    # accidentally decode a gzip header as UTF-8 text.
    with open_text(path, "rt") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def open_text(path: str | Path, mode: str = "rt"):
    path = str(path)
    return gzip.open(path, mode) if path.endswith(".gz") else open(path, mode)


def write_tsv(path: str | Path, rows: Iterable[dict[str, Any]], fields: list[str]) -> None:
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open_text(path, "wt") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields,
                                lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: row.get(k, "") for k in fields})


def run(command: list[str], log: Path | None = None, check: bool = True) -> subprocess.CompletedProcess:
    if log:
        log.parent.mkdir(parents=True, exist_ok=True)
        with open(log, "a") as handle:
            handle.write("$ " + " ".join(command) + "\n")
            result = subprocess.run(command, text=True, stdout=handle,
                                    stderr=subprocess.STDOUT, check=False)
    else:
        result = subprocess.run(command, text=True, capture_output=True, check=False)
    if check and result.returncode:
        detail = f"; see {log}" if log else f"\n{result.stderr}"
        raise RuntimeError(f"Command failed ({result.returncode}): {' '.join(command)}{detail}")
    return result


def sha256(path: str | Path, chunk_size: int = 8 * 1024 * 1024) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(chunk_size), b""):
            digest.update(chunk)
    return digest.hexdigest()


def unresolved_env(value: str) -> bool:
    return "${" in value or value.strip() == ""


def resolve_file_pattern(pattern: str) -> list[str]:
    """Resolve environment variables and a BAM/VCF glob deterministically."""
    expanded = os.path.expanduser(os.path.expandvars(pattern))
    if unresolved_env(expanded):
        return []
    return sorted(glob.glob(expanded))


def contig_from_filename(path: str) -> str | None:
    """Extract chr1/chrX-like tokens from chromosome-sharded filenames."""
    match = re.search(r"(?:^|[._-])(chr(?:[0-9]+|X|Y|M|MT))(?=[._-]|$)",
                      Path(path).name, flags=re.IGNORECASE)
    if not match:
        return None
    token = match.group(1)
    suffix = token[3:]
    return "chr" + (suffix.upper() if not suffix.isdigit() else str(int(suffix)))


def missing_autosomal_parts(pattern: str, paths: list[str]) -> list[str]:
    """Require chr1-chr22 and chrX for a nuclear chromosome-sharded input."""
    if "chr*" not in pattern:
        return []
    observed = {contig_from_filename(path) for path in paths}
    required = [*[f"chr{i}" for i in range(1, 23)], "chrX"]
    return [contig for contig in required if contig not in observed]


def paths_by_contig(paths: list[str]) -> dict[str, str]:
    """Map chromosome-sharded files to contigs and reject ambiguous duplicates."""
    mapping: dict[str, str] = {}
    for path in paths:
        contig = contig_from_filename(path)
        if contig is None:
            continue
        if contig in mapping:
            raise ValueError(f"multiple alignment parts resolve to {contig}: {mapping[contig]}, {path}")
        mapping[contig] = path
    return mapping


def variant_key(chrom: str, pos: int, ref: str, alt: str) -> str:
    return f"{chrom}:{pos}:{ref}:{alt}"


def allele_type(ref: str, alt: str) -> str:
    if len(ref) == len(alt) == 1:
        return "SNV"
    if len(ref) == len(alt) and len(ref) > 1:
        return "MNV"
    if alt.startswith(ref) and len(alt) > len(ref):
        return "INS"
    if ref.startswith(alt) and len(ref) > len(alt):
        return "DEL"
    return "COMPLEX"


def variant_type_in_scope(kind: str, config: dict) -> bool:
    """Return whether an allele type is allowed into the formal benchmark."""
    allowed = config["scope"]["variant_types"]
    return kind in {str(value).upper() for value in allowed}


def contig_in_scope(contig: str, config: dict) -> bool:
    """Return whether a contig belongs to the formal benchmark scope."""
    configured = config["scope"]["contigs"]
    return contig in {str(value) for value in configured}


def is_primary_seed(call: dict[str, str]) -> bool:
    """Whether a call is allowed to initiate a benchmark candidate."""
    return (
        call["role"] == "discovery"
        and call["platform"] in {"NGS", "TGS"}
        and call["pass"] == "1"
    )


@lru_cache(maxsize=262144)
def exact_one_sided_ci(k: int, n: int, confidence: float) -> tuple[float, float]:
    """Clopper-Pearson one-sided lower and upper confidence bounds."""
    if n <= 0:
        return 0.0, 1.0
    lower = 0.0 if k == 0 else float(beta.ppf(1.0 - confidence, k, n - k + 1))
    upper = 1.0 if k == n else float(beta.ppf(confidence, k + 1, n - k))
    return lower, upper


def dump_json(path: str | Path, value: Any) -> None:
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as handle:
        json.dump(value, handle, indent=2, sort_keys=True)
        handle.write("\n")


def die(message: str, code: int = 2) -> None:
    print(f"ERROR: {message}", file=sys.stderr)
    raise SystemExit(code)
