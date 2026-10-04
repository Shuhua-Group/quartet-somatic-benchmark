#!/usr/bin/env python3
import argparse
import csv
import hashlib
from collections import Counter
from pathlib import Path

EXPECTED = {
    "review": 1613,
    "positive": 1595,
    "primary_membership": 1558,
    "primary_scoring": 1192,
    "linear_membership": 21,
    "linear_scoring": 19,
    "pangenome_membership": 16,
    "pangenome_scoring": 14,
    "hold": 17,
    "artifact": 1,
}

FUNCTIONAL = {
    "missense_variant",
    "stop_gained",
    "stop_lost",
    "start_lost",
    "splice_donor_variant",
    "splice_acceptor_variant",
}

def read_tsv(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))

def write_tsv(path, rows, fields):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)

def identity(row):
    return (row["chrom"], row["pos"], row["ref"], row["alt"])

def analysis_layer(row):
    layer = row["release_layer"]
    score = row["scoring_eligible"] == "1"
    if layer.startswith("PRIMARY_"):
        return "PRIMARY_SCORING" if score else "PRIMARY_MEMBERSHIP_NONSCORING"
    if layer == "EXTENSION_LINEAR_SPECIFIC":
        return "LINEAR_SPECIFIC_SCORING" if score else "LINEAR_SPECIFIC_NONSCORING"
    if layer == "EXTENSION_PANGENOME_RESCUED":
        return "PANGENOME_RESCUED_SCORING" if score else "PANGENOME_RESCUED_NONSCORING"
    if layer == "EXCLUDED_HOLD":
        return "HOLD"
    if layer == "EXCLUDED_ARTIFACT":
        return "ARTIFACT"
    raise ValueError(f"unexpected release_layer: {layer}")

def functional_priority(row):
    terms = {x for x in (row.get("vep_transcript_consequences") or "").split(",") if x}
    severe = row.get("vep_most_severe_consequence") or ""
    return severe in FUNCTIONAL or bool(terms & FUNCTIONAL)

def check_counts(rows):
    obs = {
        "review": len(rows),
        "positive": sum(r["final_igv_disposition"] == "IGV_PASS" for r in rows),
        "primary_membership": sum(r["release_layer"].startswith("PRIMARY_") for r in rows),
        "primary_scoring": sum(r["release_layer"].startswith("PRIMARY_") and r["scoring_eligible"] == "1" for r in rows),
        "linear_membership": sum(r["release_layer"] == "EXTENSION_LINEAR_SPECIFIC" for r in rows),
        "linear_scoring": sum(r["release_layer"] == "EXTENSION_LINEAR_SPECIFIC" and r["scoring_eligible"] == "1" for r in rows),
        "pangenome_membership": sum(r["release_layer"] == "EXTENSION_PANGENOME_RESCUED" for r in rows),
        "pangenome_scoring": sum(r["release_layer"] == "EXTENSION_PANGENOME_RESCUED" and r["scoring_eligible"] == "1" for r in rows),
        "hold": sum(r["release_layer"] == "EXCLUDED_HOLD" for r in rows),
        "artifact": sum(r["release_layer"] == "EXCLUDED_ARTIFACT" for r in rows),
    }
    if obs != EXPECTED:
        raise SystemExit(f"ERROR final count contract mismatch expected={EXPECTED} observed={obs}")
    return obs

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--registry", type=Path, required=True)
    parser.add_argument("--annotation", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    registry = read_tsv(args.registry)
    annotation = read_tsv(args.annotation)
    if len(registry) != 1613 or len(annotation) != 1613:
        raise SystemExit(f"ERROR row closure registry={len(registry)} annotation={len(annotation)}")
    for label, rows in (("registry", registry), ("annotation", annotation)):
        ids = [r["variant_id"] for r in rows]
        if len(set(ids)) != len(ids):
            raise SystemExit(f"ERROR duplicate variant_id in {label}")
        for row in rows:
            expected = f'{row["chrom"]}:{row["pos"]}:{row["ref"]}:{row["alt"]}'
            if row["variant_id"] != expected:
                raise SystemExit(f"ERROR identity mismatch {label}: {row['variant_id']} != {expected}")

    ann = {r["variant_id"]: r for r in annotation}
    if set(ann) != {r["variant_id"] for r in registry}:
        raise SystemExit("ERROR annotation/registry ID symmetric difference")
    annotation_fields = [x for x in annotation[0] if x.startswith("vep_") or x.startswith("clinvar_")]
    merged = []
    for row in registry:
        other = ann[row["variant_id"]]
        if identity(row) != identity(other):
            raise SystemExit(f"ERROR exact allele mismatch: {row['variant_id']}")
        out = dict(row)
        out.update({field: other.get(field, "") for field in annotation_fields})
        out["analysis_layer"] = analysis_layer(out)
        out["functional_priority"] = "1" if functional_priority(out) else "0"
        merged.append(out)

    counts = check_counts(merged)
    tables = args.output / "tables"
    source = args.output / "source_data"
    fields = list(merged[0])
    write_tsv(tables / "LCL5.final_membership.annotation.1613.tsv", merged, fields)

    subsets = {
        "LCL5.positive_membership.annotation.1595.tsv": [r for r in merged if r["final_igv_disposition"] == "IGV_PASS"],
        "LCL5.primary_membership.annotation.1558.tsv": [r for r in merged if r["release_layer"].startswith("PRIMARY_")],
        "LCL5.primary_scoring.annotation.1192.tsv": [r for r in merged if r["release_layer"].startswith("PRIMARY_") and r["scoring_eligible"] == "1"],
        "LCL5.linear_specific.membership.annotation.21.tsv": [r for r in merged if r["release_layer"] == "EXTENSION_LINEAR_SPECIFIC"],
        "LCL5.linear_specific.scoring.annotation.19.tsv": [r for r in merged if r["release_layer"] == "EXTENSION_LINEAR_SPECIFIC" and r["scoring_eligible"] == "1"],
        "LCL5.pangenome_rescued.membership.annotation.16.tsv": [r for r in merged if r["release_layer"] == "EXTENSION_PANGENOME_RESCUED"],
        "LCL5.pangenome_rescued.scoring.annotation.14.tsv": [r for r in merged if r["release_layer"] == "EXTENSION_PANGENOME_RESCUED" and r["scoring_eligible"] == "1"],
        "LCL5.functional_priority.annotation.tsv": [r for r in merged if r["functional_priority"] == "1"],
    }
    for name, rows in subsets.items():
        write_tsv(tables / name, rows, fields)

    layer_order = [
        "PRIMARY_SCORING", "PRIMARY_MEMBERSHIP_NONSCORING",
        "LINEAR_SPECIFIC_SCORING", "LINEAR_SPECIFIC_NONSCORING",
        "PANGENOME_RESCUED_SCORING", "PANGENOME_RESCUED_NONSCORING",
        "HOLD", "ARTIFACT",
    ]
    summary = []
    consequence = []
    functional = []
    clinvar = []
    for layer in layer_order:
        part = [r for r in merged if r["analysis_layer"] == layer]
        if not part:
            continue
        n = len(part)
        fp = sum(r["functional_priority"] == "1" for r in part)
        summary.append({
            "analysis_layer": layer,
            "variants": n,
            "functional_priority": fp,
            "functional_priority_fraction": f"{fp/n:.10f}",
            "clinvar_exact_match": sum(r.get("clinvar_exact_allele_match") == "PASS" for r in part),
            "clinvar_onc_nonempty": sum(bool(r.get("clinvar_onc")) for r in part),
            "clinvar_sci_nonempty": sum(bool(r.get("clinvar_sci")) for r in part),
        })
        functional.extend([
            {"analysis_layer": layer, "category": "Functional priority", "count": fp, "denominator": n, "fraction": f"{fp/n:.10f}"},
            {"analysis_layer": layer, "category": "Other consequence", "count": n-fp, "denominator": n, "fraction": f"{(n-fp)/n:.10f}"},
        ])
        for term, count in sorted(Counter(r.get("vep_most_severe_consequence") or "EMPTY" for r in part).items(), key=lambda x: (-x[1], x[0])):
            consequence.append({"analysis_layer": layer, "consequence": term, "count": count, "denominator": n, "fraction": f"{count/n:.10f}"})
        for field in ("clinvar_exact_allele_match", "clinvar_clnsig", "clinvar_sci", "clinvar_onc"):
            for value, count in sorted(Counter((r.get(field) or "EMPTY") for r in part).items(), key=lambda x: (-x[1], x[0])):
                clinvar.append({"analysis_layer": layer, "field": field, "value": value, "count": count, "denominator": n})

    write_tsv(tables / "annotation_summary_by_analysis_layer.tsv", summary, list(summary[0]))
    write_tsv(tables / "consequence_by_analysis_layer.tsv", consequence, list(consequence[0]))
    write_tsv(tables / "functional_priority_by_analysis_layer.tsv", functional, list(functional[0]))
    write_tsv(tables / "clinvar_by_analysis_layer.tsv", clinvar, list(clinvar[0]))

    positive_consequence = [r for r in consequence if r["analysis_layer"] not in {"HOLD", "ARTIFACT"}]
    write_tsv(source / "SourceData_final_annotation_consequence.tsv", positive_consequence, list(positive_consequence[0]))
    write_tsv(source / "SourceData_final_annotation_functional_priority.tsv", functional, list(functional[0]))

    exact_matches = sum(r.get("clinvar_exact_allele_match") == "PASS" for r in merged)
    onc = sum(bool(r.get("clinvar_onc")) for r in merged)
    sci = sum(bool(r.get("clinvar_sci")) for r in merged)
    report = "# Final membership-stratified functional and ClinVar annotation\n\n"
    report += "## Frozen closure\n\n"
    report += "- Review universe: 1,613 exact GRCh38 SNVs.\n"
    report += "- Positive membership: 1,595; primary 1,558; linear-specific 21; pangenome-rescued 16.\n"
    report += "- Scoring sets: primary 1,192; linear-specific 19; pangenome-rescued 14.\n"
    report += f"- Functional-priority definition: {', '.join(sorted(FUNCTIONAL))}.\n"
    report += f"- Exact ClinVar allele matches: {exact_matches}/1,613; non-empty ONC: {onc}; non-empty SCI: {sci}.\n\n"
    report += "## Interpretation boundary\n\n"
    report += "This is a descriptive census of the frozen release. Functional consequence does not alter membership or scoring eligibility. ClinVar NO_RECORD is absence of an exact allele record in the frozen release, not evidence of benignity or absent oncogenic potential. No inferential P values are calculated because the release layers are deterministically defined, not independent biological samples.\n"
    (tables / "ANNOTATION_RELEASE_AUDIT.md").write_text(report, encoding="utf-8")
    print("FINAL_ANNOTATION_JOIN=PASS " + " ".join(f"{k}={v}" for k, v in counts.items()))
    print(f"FINAL_ANNOTATION_CLINVAR=PASS exact={exact_matches} onc={onc} sci={sci}")

if __name__ == "__main__":
    main()
