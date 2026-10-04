#!/usr/bin/env python3
import argparse
import csv
import hashlib
from collections import Counter
from pathlib import Path

ALLOWED = {"IGV_PASS", "IGV_HOLD_UNCERTAIN", "IGV_REJECT_ARTIFACT", "NOT_REVIEWABLE"}
EXPECTED = {"IGV_PASS": 1595, "IGV_HOLD_UNCERTAIN": 17, "IGV_REJECT_ARTIFACT": 1}

def read_tsv(path):
    with open(path, newline="", encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))

def variant_contract(row):
    parts = row["variant_id"].split(":")
    if len(parts) != 4:
        raise ValueError(f"invalid variant_id: {row['variant_id']}")
    chrom, pos, ref, alt = parts
    if (chrom, pos, ref, alt) != (row["chrom"], str(row["pos"]), row["ref"], row["alt"]):
        raise ValueError(f"ID/field mismatch: {row['variant_id']}")
    if ref == alt or not ref or not alt:
        raise ValueError(f"invalid alleles: {row['variant_id']}")

def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--comparison", required=True)
    ap.add_argument("--adjudication", required=True)
    ap.add_argument("--output-dir", required=True)
    args = ap.parse_args()

    comparison = read_tsv(args.comparison)
    adjudication = read_tsv(args.adjudication)
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)

    if len(comparison) != 1613:
        raise SystemExit(f"comparison rows != 1613: {len(comparison)}")
    ids = [r["variant_id"] for r in comparison]
    if len(set(ids)) != 1613:
        raise SystemExit("comparison variant IDs are not unique")
    for row in comparison:
        variant_contract(row)

    adj = {r["variant_id"]: r for r in adjudication}
    if len(adjudication) != 9 or len(adj) != 9:
        raise SystemExit("adjudication must contain exactly 9 unique variants")

    conflicts = {r["variant_id"] for r in comparison if r["exact_agreement"] != "1"}
    if conflicts != set(adj):
        raise SystemExit(f"conflict/adjudication ID mismatch: conflict_only={sorted(conflicts-set(adj))}; adjudication_only={sorted(set(adj)-conflicts)}")

    output_rows = []
    for row in comparison:
        vid = row["variant_id"]
        a, b = row["reviewer_A_decision"], row["reviewer_B_decision"]
        if row["exact_agreement"] == "1":
            if a != b:
                raise SystemExit(f"exact_agreement=1 but decisions differ: {vid}")
            final = a
            source = "A_B_AGREEMENT"
            adjudicator = ""
            adjudication_date = ""
            primary_reason = row["reviewer_A_reason"] or row["reviewer_B_reason"]
            secondary_reason = ""
        else:
            ar = adj[vid]
            if ar["reviewer_A_decision"] != a or ar["reviewer_B_decision"] != b:
                raise SystemExit(f"adjudication does not reproduce locked A/B decisions: {vid}")
            final = ar["adjudicated_decision"]
            source = "ADJUDICATION_V2"
            adjudicator = ar["adjudicator"]
            adjudication_date = ar["adjudication_date"]
            primary_reason = ar["primary_reason"]
            secondary_reason = ar["secondary_reason"]
        if final not in ALLOWED:
            raise SystemExit(f"invalid final disposition: {vid} {final}")
        output_rows.append({
            "variant_id": vid, "chrom": row["chrom"], "pos": row["pos"],
            "ref": row["ref"], "alt": row["alt"], "review_queue": row["review_queue"],
            "reviewer_A_decision": a, "reviewer_B_decision": b,
            "final_igv_disposition": final, "final_source": source,
            "primary_reason": primary_reason, "secondary_reason": secondary_reason,
            "adjudicator": adjudicator, "adjudication_date": adjudication_date,
        })

    counts = Counter(r["final_igv_disposition"] for r in output_rows)
    if dict(counts) != EXPECTED:
        raise SystemExit(f"unexpected final counts: {dict(counts)} expected={EXPECTED}")

    fields = list(output_rows[0])
    membership = out / "LCL5.post_manual_IGV_membership.tsv"
    with open(membership, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader(); writer.writerows(output_rows)

    suffix = {"IGV_PASS": "pass", "IGV_HOLD_UNCERTAIN": "uncertain", "IGV_REJECT_ARTIFACT": "artifact"}
    for decision, label in suffix.items():
        selected = [r for r in output_rows if r["final_igv_disposition"] == decision]
        selected.sort(key=lambda r: (r["chrom"], int(r["pos"]), r["ref"], r["alt"]))
        with open(out / f"LCL5.post_manual.{label}.ids.txt", "w", encoding="utf-8") as ids_out, open(out / f"LCL5.post_manual.{label}.bed", "w", encoding="utf-8") as bed_out:
            for r in selected:
                ids_out.write(r["variant_id"] + "\n")
                bed_out.write(f"{r['chrom']}\t{int(r['pos'])-1}\t{r['pos']}\t{r['variant_id']}\n")

    summary = out / "membership_summary.tsv"
    with open(summary, "w", encoding="utf-8") as handle:
        handle.write("metric\tvalue\n")
        handle.write("total_variants\t1613\n")
        for key in ("IGV_PASS", "IGV_HOLD_UNCERTAIN", "IGV_REJECT_ARTIFACT"):
            handle.write(f"{key}\t{counts[key]}\n")
        handle.write("NOT_REVIEWABLE\t0\n")
        handle.write("membership_gate\tPASS\n")

    outputs = [membership, summary]
    outputs += [out / f"LCL5.post_manual.{label}.{ext}" for label in suffix.values() for ext in ("ids.txt", "bed")]
    with open(out / "outputs.sha256", "w", encoding="utf-8") as handle:
        for path in outputs:
            handle.write(f"{sha256(path)}  {path.relative_to(out)}\n")
    (out / "completed.txt").write_text("POST_MANUAL_MEMBERSHIP=PASS\n", encoding="utf-8")
    print(f"POST_MANUAL_MEMBERSHIP=PASS total=1613 pass={counts['IGV_PASS']} hold={counts['IGV_HOLD_UNCERTAIN']} reject={counts['IGV_REJECT_ARTIFACT']}")

if __name__ == "__main__":
    main()
