#!/usr/bin/env python3
import bisect
import csv
import gzip
import hashlib
import io
import math
from collections import defaultdict
from pathlib import Path


def open_text(path):
    path = str(path)
    return gzip.open(path, "rt", encoding="utf-8", newline="") if path.endswith(".gz") else open(path, encoding="utf-8", newline="")


def read_tsv(path):
    with open_text(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        rows = list(reader)
        return reader.fieldnames or [], rows


def _text_writer(path):
    path = Path(path)
    if str(path).endswith(".gz"):
        raw = path.open("wb")
        gz = gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0)
        text = io.TextIOWrapper(gz, encoding="utf-8", newline="")
        return raw, gz, text
    text = path.open("w", encoding="utf-8", newline="")
    return None, None, text


def write_tsv(path, fields, rows):
    raw, gz, handle = _text_writer(path)
    try:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    finally:
        handle.close()
        if gz is not None and not gz.closed:
            gz.close()
        if raw is not None and not raw.closed:
            raw.close()


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def require_fields(fields, required, label):
    missing = [field for field in required if field not in fields]
    if missing:
        raise SystemExit(f"{label} missing fields: {','.join(missing)}")


def as_int(value, label):
    try:
        return int(value)
    except (TypeError, ValueError):
        raise SystemExit(f"invalid integer for {label}: {value!r}")


def as_float(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return math.nan


def load_copy_state(path):
    intervals = defaultdict(list)
    records = 0
    with open_text(path) as handle:
        for line_number, line in enumerate(handle, 1):
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 4:
                raise SystemExit(f"invalid copy-state BED line {line_number}: fewer than 4 fields")
            chrom, start_text, end_text, state = fields[:4]
            start = as_int(start_text, f"copy-state start line {line_number}")
            end = as_int(end_text, f"copy-state end line {line_number}")
            if start < 0 or end <= start or not state:
                raise SystemExit(f"invalid copy-state BED line {line_number}: {line.rstrip()}")
            intervals[chrom].append((start, end, state))
            records += 1
    if not records:
        raise SystemExit("copy-state BED has no records")
    starts = {}
    for chrom, values in intervals.items():
        values.sort()
        previous_end = -1
        for start, end, state in values:
            if start < previous_end:
                raise SystemExit(f"overlapping copy-state segments on {chrom}: start={start} previous_end={previous_end}")
            previous_end = end
        starts[chrom] = [x[0] for x in values]
    return intervals, starts, records


def annotate_copy_state(chrom, pos1, intervals, starts):
    values = intervals.get(chrom, [])
    if not values:
        return "UNASSESSED"
    point = pos1 - 1
    index = bisect.bisect_right(starts[chrom], point) - 1
    if index >= 0:
        start, end, state = values[index]
        if start <= point < end:
            return state
    return "UNASSESSED"


def write_input_manifest(path, specs):
    rows = []
    for label, file_path in specs:
        file_path = Path(file_path)
        rows.append({
            "label": label,
            "path": str(file_path),
            "bytes": file_path.stat().st_size,
            "sha256": sha256(file_path),
        })
    write_tsv(path, ["label", "path", "bytes", "sha256"], rows)

