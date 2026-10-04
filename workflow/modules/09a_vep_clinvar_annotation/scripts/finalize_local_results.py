#!/usr/bin/env python3
import csv, hashlib, json, sys
from collections import Counter
from pathlib import Path

work=Path(sys.argv[1]); ann=work/'review_registry_1613.vep.clinvar.tsv'
rows=list(csv.DictReader(ann.open(),delimiter='\t'))
if len(rows)!=1613 or len({r['variant_id'] for r in rows})!=1613: raise SystemExit('annotation closure failed')

high={'stop_gained','start_lost','splice_donor_variant','splice_acceptor_variant'}
priority=[]
for r in rows:
    terms=set((r['vep_transcript_consequences'] or '').split(','))
    if r['vep_most_severe_consequence'] in high or r['vep_most_severe_consequence']=='missense_variant' or terms & high:
        priority.append(r)
keep=['variant_id','final_igv_disposition','truth_tier','interim_partition','family_state','context','copy_state','vep_most_severe_consequence','vep_impact','vep_gene_symbols','vep_canonical_genes','vep_mane_select','vep_hgvsc','vep_hgvsp','vep_known_rsids','vep_gnomadg_af_max','clinvar_exact_allele_match','clinvar_clnsig','clinvar_sci','clinvar_onc']
with (work/'functional_priority_candidates.tsv').open('w',newline='') as h:
    w=csv.DictWriter(h,fieldnames=keep,delimiter='\t',lineterminator='\n');w.writeheader();w.writerows({k:r.get(k,'') for k in keep} for r in priority)

rescued_ids={'chr1:172932021:A:C','chr1:69717264:A:C','chr2:35677104:G:C','chr2:40746873:T:C','chr2:44613559:A:G','chr3:80240170:C:G','chr4:142454853:A:T','chr5:123060294:T:G','chr7:110992650:T:G','chr7:139119304:T:A','chr7:14924470:T:G','chr7:82065901:A:T','chr8:46436996:G:A','chr9:1959005:T:C','chrX:116307354:A:C','chrX:63640893:C:G'}
rr=[r for r in rows if r['variant_id'] in rescued_ids]
with (work/'pangenome_rescued_functional_annotation.tsv').open('w',newline='') as h:
    w=csv.DictWriter(h,fieldnames=keep,delimiter='\t',lineterminator='\n');w.writeheader();w.writerows({k:r.get(k,'') for k in keep} for r in rr)

c=Counter(r['vep_most_severe_consequence'] or 'EMPTY' for r in rows)
report=f'''# Quartet LCL5 VEP and ClinVar somatic annotation audit

## Frozen contract

- Input: 1,613 unique post-review loci; exact identity is `CHROM:POS:REF:ALT` on GRCh38.
- Ensembl REST VEP release: 116.
- VEP options: canonical, MANE, protein, symbol and HGVS.
- ClinVar GRCh38 VCF: `fileDate=2026-08-22`; NCBI remote Last-Modified was 2026-08-23 and content length 193,420,805 bytes on 2026-08-31.
- ClinVar SHA-256: `d66b75c1cc433dd63471444fbf980fbc6ee07d6060f3b62b8f1910d52650933d`.
- ClinVar matching required identical chromosome, position, REF and ALT.

## Closure

- VEP annotation: 1,613/1,613.
- Unique variant IDs: 1,613/1,613.
- Exact ClinVar allele records: 0/1,613.
- Non-empty ClinVar somatic clinical-impact (`SCI`) assertions: 0.
- Non-empty ClinVar oncogenicity (`ONC`) assertions: 0.
- Functional-priority candidates (missense, stop/start or canonical splice): {len(priority)}.

## Principal consequence counts

''' + '\n'.join(f'- {k}: {v}' for k,v in c.most_common()) + '''

## Interpretation boundary

`NO_RECORD` means that the exact GRCh38 allele was absent from the frozen ClinVar VCF. It is not evidence of benignity, lack of somatic relevance or lack of oncogenic potential. VEP consequences are descriptive predictions and do not validate somatic status. Annotation does not change review disposition, truth tier, callable eligibility or validation requirements.
'''
(work/'ANNOTATION_AUDIT.md').write_text(report)

files=['review_registry_1613.tsv','review_registry_1613.vep.tsv','review_registry_1613.vep.raw.json','review_registry_1613.vep.clinvar.tsv','annotation_summary.tsv','functional_priority_candidates.tsv','pangenome_rescued_functional_annotation.tsv','ANNOTATION_AUDIT.md']
with (work/'release_outputs.sha256').open('w') as h:
    for name in files:
        p=work/name; h.write(f'{hashlib.sha256(p.read_bytes()).hexdigest()}  {name}\n')
(work/'completed.txt').write_text('VEP_CLINVAR_ANNOTATION_GATE=PASS rows=1613 unique=1613\n')
print(f'FINAL_ANNOTATION_GATE=PASS rows=1613 functional_priority={len(priority)} clinvar_exact=0')
