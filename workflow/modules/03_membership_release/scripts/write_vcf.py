#!/usr/bin/env python3
import argparse
import csv


def clean(value):
    value = str(value) if value not in (None, "") else "."
    return value.replace(";", ",").replace("=", ":").replace(" ", "_")


ap = argparse.ArgumentParser()
ap.add_argument("--registry", required=True)
ap.add_argument("--fai", required=True)
ap.add_argument("--output", required=True)
a = ap.parse_args()
rows = list(csv.DictReader(open(a.registry), delimiter="\t"))
with open(a.output, "w") as w:
    w.write("##fileformat=VCFv4.3\n")
    w.write("##source=quartet-lcl5-final-membership-integration-0.1.1\n")
    w.write("##reference=GRCh38_no_alt_analysis_set\n")
    for line in open(a.fai):
        f = line.rstrip().split("\t")
        if f[0] in {*(f"chr{i}" for i in range(1, 23)), "chrX"}:
            w.write(f"##contig=<ID={f[0]},length={f[1]}>\n")
    for ident, desc in (
        ("RELEASE_LAYER", "Frozen release membership layer"),
        ("FAMILY_STATE", "Corrected final family state"),
        ("IGV", "Final blinded dual-review/adjudication disposition"),
        ("REQUIRED_REGION", "Independent callable region required for scoring"),
        ("SCORING_ELIGIBLE", "1 if exact REF span is inside the matched callable benchmark region"),
        ("COPY_STATE", "Canonical copy-state annotation; not a positive gate"),
        ("SMAHT_CONTEXT", "SMaHT regional annotation"),
    ):
        typ = "Integer" if ident == "SCORING_ELIGIBLE" else "String"
        w.write(f'##INFO=<ID={ident},Number=1,Type={typ},Description="{desc}">\n')
    w.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    for r in rows:
        info = ";".join([
            "RELEASE_LAYER=" + clean(r["release_layer"]),
            "FAMILY_STATE=" + clean(r["final_family_state"]),
            "IGV=" + clean(r["final_igv_disposition"]),
            "REQUIRED_REGION=" + clean(r["required_scoring_region"]),
            "SCORING_ELIGIBLE=" + clean(r["scoring_eligible"]),
            "COPY_STATE=" + clean(r["copy_state_final"]),
            "SMAHT_CONTEXT=" + clean(r["smaht_context_final"]),
        ])
        w.write("\t".join([r["chrom"], r["pos"], r["variant_id"], r["ref"], r["alt"], ".", "PASS", info]) + "\n")
