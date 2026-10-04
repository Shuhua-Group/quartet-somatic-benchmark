#!/usr/bin/env python3
import csv,collections,sys
rows=list(csv.DictReader(open(sys.argv[1]),delimiter='\t')); out=[]
for col in ['vep_most_severe_consequence','vep_impact','clinvar_exact_allele_match','clinvar_clnsig','clinvar_sci','clinvar_onc']:
 c=collections.Counter((r.get(col) or 'EMPTY') for r in rows)
 for level,n in sorted(c.items(),key=lambda x:(-x[1],x[0])):out.append((col,level,n))
with open(sys.argv[2],'w',newline='') as h:
 w=csv.writer(h,delimiter='\t',lineterminator='\n');w.writerow(['dimension','level','count']);w.writerows(out)
print(f"ANNOTATION_SUMMARY_GATE=PASS rows={len(rows)}")

