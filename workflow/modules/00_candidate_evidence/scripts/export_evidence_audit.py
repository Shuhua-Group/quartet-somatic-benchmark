#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
from collections import defaultdict

from common import open_text, write_tsv


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Export all platform/reference-arm evidence without overwriting correlated rows"
    )
    parser.add_argument("--classification", required=True)
    parser.add_argument("--evidence", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    actionable: dict[str, list[dict[str, str]]] = defaultdict(list)
    with open_text(args.classification, "rt") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row.get("review_tier") != "NOT_ACTIONABLE":
                actionable[row["variant_id"]].append(row)

    output_rows: list[dict[str, str]] = []
    evidence_fields: list[str] = []
    with open_text(args.evidence, "rt") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        evidence_fields = list(reader.fieldnames or [])
        for evidence in reader:
            for decision in actionable.get(evidence["variant_id"], []):
                sample = evidence["sample"]
                if sample == decision["target"]:
                    family_role = "TARGET"
                elif sample == decision["cotwin"]:
                    family_role = "COTWIN"
                else:
                    family_role = "PARENT"
                independence = (
                    "PRIMARY_PLATFORM" if evidence["ci_primary"] == "1"
                    else "CORRELATED_REFERENCE_ARM"
                )
                output_rows.append({
                    "decision_target": decision["target"],
                    "decision_classification": decision["classification"],
                    "review_tier": decision["review_tier"],
                    "review_priority": decision["review_priority"],
                    "family_role": family_role,
                    "evidence_independence": independence,
                    **evidence,
                })

    fields = [
        "decision_target", "decision_classification", "review_tier",
        "review_priority", "family_role", "evidence_independence",
        *evidence_fields,
    ]
    write_tsv(args.output, output_rows, fields)
    print(
        f"wrote {len(output_rows)} long-format evidence rows for "
        f"{sum(len(v) for v in actionable.values())} actionable decisions"
    )


if __name__ == "__main__":
    main()
