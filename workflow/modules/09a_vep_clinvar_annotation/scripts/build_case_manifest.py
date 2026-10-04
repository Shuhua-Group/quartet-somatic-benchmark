#!/usr/bin/env python3
import csv,shutil,sys
from pathlib import Path
mem,shift,master,out=map(Path,sys.argv[1:5]);out.mkdir(parents=True,exist_ok=True);(out/'igv_png').mkdir(exist_ok=True)
M={r['variant_id']:r for r in csv.DictReader(mem.open(),delimiter='\t') if r['tier2_class']=='pangenome_rescued'}
if len(M)!=16:raise SystemExit(f"ERROR expected 16 pangenome-rescued, observed {len(M)}")
S={}
for r in csv.DictReader(shift.open(),delimiter='\t'):S[(r['variant_id'],r['platform'])]=r
R={r['variant_id']:r for r in csv.DictReader(master.open(),delimiter='\t')}
if not set(M)<=set(R):raise SystemExit('ERROR IGV master missing pangenome-rescued IDs')
main={'chrX:116307354:A:C':1,'chr7:14924470:T:G':2}
fields=['variant_id','figure_set','figure_order','chrom','pos','ref','alt','context','canonical_copy_state','family_state','technical_flags','NGS_graph_minus_linear_depth','NGS_graph_minus_linear_alt','NGS_graph_minus_linear_vaf','TGS_graph_minus_linear_depth','TGS_graph_minus_linear_alt','TGS_graph_minus_linear_vaf','source_snapshot','collected_snapshot']
rows=[]
for vid,m in M.items():
 src=Path(R[vid]['snapshot_file']); dst=out/'igv_png'/(vid.replace(':','_')+'.png')
 if not src.is_file() or src.stat().st_size==0:raise SystemExit(f"ERROR missing IGV snapshot: {src}")
 shutil.copy2(src,dst); n=S[(vid,'NGS')];t=S[(vid,'TGS')]
 rows.append({'variant_id':vid,'figure_set':'MAIN' if vid in main else 'SUPPLEMENT','figure_order':main.get(vid,100),'chrom':m['chrom'],'pos':m['pos'],'ref':m['ref'],'alt':m['alt'],'context':m['context'],'canonical_copy_state':m['canonical_copy_state'],'family_state':m['family_state'],'technical_flags':m['technical_flags'],'NGS_graph_minus_linear_depth':n['graph_minus_linear_depth'],'NGS_graph_minus_linear_alt':n['graph_minus_linear_alt'],'NGS_graph_minus_linear_vaf':n['graph_minus_linear_vaf'],'TGS_graph_minus_linear_depth':t['graph_minus_linear_depth'],'TGS_graph_minus_linear_alt':t['graph_minus_linear_alt'],'TGS_graph_minus_linear_vaf':t['graph_minus_linear_vaf'],'source_snapshot':str(src),'collected_snapshot':str(dst)})
rows.sort(key=lambda r:(0 if r['figure_set']=='MAIN' else 1,int(r['figure_order']),r['variant_id']))
with (out/'pangenome_rescued_case_manifest.tsv').open('w',newline='') as h:
 w=csv.DictWriter(h,fieldnames=fields,delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
import subprocess
with (out/'outputs.sha256').open('w') as h:
 for p in [out/'pangenome_rescued_case_manifest.tsv']+sorted((out/'igv_png').glob('*.png')):
  z=subprocess.check_output(['sha256sum',str(p)],text=True);h.write(z)
(out/'completed.txt').write_text('PASS loci=16 main=2 supplement=14\n')
print('IGV_CASE_COLLECTION_GATE=PASS loci=16 main=2 supplement=14')

