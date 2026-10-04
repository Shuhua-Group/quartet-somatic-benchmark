#!/usr/bin/env python3
"""Join two locked, blinded reviewer TSVs and compute exact agreement.

XLSX workbooks are deliberately not parsed here: each workbook is archived
unchanged, then exported once to the documented normalized TSV schema. This
keeps spreadsheet layout changes out of the scientific decision logic.
"""
import argparse
import csv
from pathlib import Path

REQUIRED_REVIEW = {
    "variant_id", "chrom", "pos", "ref", "alt", "decision", "reason",
    "reviewer_code", "review_date", "rules_version",
}
REQUIRED_KEY = {"variant_id", "chrom", "pos", "ref", "alt", "review_queue"}
DECISION_MAP = {
    "PASS": "IGV_PASS", "IGV_PASS": "IGV_PASS",
    "HOLD": "IGV_HOLD_UNCERTAIN", "UNCERTAIN": "IGV_HOLD_UNCERTAIN",
    "IGV_HOLD_UNCERTAIN": "IGV_HOLD_UNCERTAIN",
    "REJECT": "IGV_REJECT_ARTIFACT", "ARTIFACT": "IGV_REJECT_ARTIFACT",
    "IGV_REJECT_ARTIFACT": "IGV_REJECT_ARTIFACT",
    "NOT_REVIEWABLE": "NOT_REVIEWABLE",
}


def read_unique(path, required):
    with open(path, newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = sorted(required - set(reader.fieldnames or []))
        if missing:
            raise SystemExit(f"{path}: missing fields: {','.join(missing)}")
        rows = list(reader)
    keyed = {}
    for row in rows:
        vid = row["variant_id"]
        if not vid or vid in keyed:
            raise SystemExit(f"{path}: empty or duplicate variant_id: {vid}")
        parts = vid.split(":")
        if len(parts) != 4 or tuple(parts) != (
            row["chrom"], str(row["pos"]), row["ref"], row["alt"]
        ):
            raise SystemExit(f"{path}: allele identity mismatch: {vid}")
        keyed[vid] = row
    return keyed


def canonical_decision(value, path, vid):
    key = value.strip().upper()
    if key not in DECISION_MAP:
        raise SystemExit(f"{path}: invalid decision for {vid}: {value}")
    return DECISION_MAP[key]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reviewer-a", required=True)
    ap.add_argument("--reviewer-b", required=True)
    ap.add_argument("--provenance-key", required=True)
    ap.add_argument("--output", required=True)
    ap.add_argument("--expected-loci", type=int, default=1613)
    ap.add_argument("--expected-conflicts", type=int, default=9)
    args = ap.parse_args()

    a = read_unique(args.reviewer_a, REQUIRED_REVIEW)
    b = read_unique(args.reviewer_b, REQUIRED_REVIEW)
    key = read_unique(args.provenance_key, REQUIRED_KEY)
    expected = args.expected_loci
    if len(a) != expected or len(b) != expected or len(key) != expected:
        raise SystemExit(
            f"row contract failed: A={len(a)} B={len(b)} key={len(key)} expected={expected}"
        )
    if set(a) != set(b) or set(a) != set(key):
        raise SystemExit("reviewer/provenance variant sets differ")

    a_codes = {r["reviewer_code"].strip() for r in a.values()}
    b_codes = {r["reviewer_code"].strip() for r in b.values()}
    if len(a_codes) != 1 or "" in a_codes or len(b_codes) != 1 or "" in b_codes:
        raise SystemExit("each locked review must contain one non-empty reviewer_code")
    if a_codes == b_codes:
        raise SystemExit("reviewer A and B codes must differ")
    for label, rows in (("A", a), ("B", b)):
        for vid, row in rows.items():
            if not row["review_date"].strip() or not row["rules_version"].strip():
                raise SystemExit(f"reviewer {label}: missing date/rules version for {vid}")

    chrom_order = {f"chr{i}": i for i in range(1, 23)}
    chrom_order["chrX"] = 23
    fields = [
        "variant_id", "chrom", "pos", "ref", "alt", "review_queue",
        "reviewer_A_decision", "reviewer_A_reason", "reviewer_B_decision",
        "reviewer_B_reason", "exact_agreement",
    ]
    rows_out = []
    conflicts = 0
    for vid in sorted(a, key=lambda x: (chrom_order.get(a[x]["chrom"], 99), int(a[x]["pos"]), x)):
        for label, row in (("A", a[vid]), ("B", b[vid]), ("key", key[vid])):
            identity = (row["chrom"], str(row["pos"]), row["ref"], row["alt"])
            expected_identity = (a[vid]["chrom"], str(a[vid]["pos"]), a[vid]["ref"], a[vid]["alt"])
            if identity != expected_identity:
                raise SystemExit(f"{label} identity differs for {vid}")
        da = canonical_decision(a[vid]["decision"], args.reviewer_a, vid)
        db = canonical_decision(b[vid]["decision"], args.reviewer_b, vid)
        agreement = int(da == db)
        conflicts += 1 - agreement
        rows_out.append({
            "variant_id": vid, "chrom": a[vid]["chrom"], "pos": a[vid]["pos"],
            "ref": a[vid]["ref"], "alt": a[vid]["alt"],
            "review_queue": key[vid]["review_queue"],
            "reviewer_A_decision": da, "reviewer_A_reason": a[vid]["reason"],
            "reviewer_B_decision": db, "reviewer_B_reason": b[vid]["reason"],
            "exact_agreement": str(agreement),
        })
    if conflicts != args.expected_conflicts:
        raise SystemExit(f"conflict count={conflicts}, expected={args.expected_conflicts}")

    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    with open(output, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader(); writer.writerows(rows_out)
    print(f"DUAL_REVIEW_COMPARISON=PASS loci={len(rows_out)} conflicts={conflicts}")


if __name__ == "__main__":
    main()
