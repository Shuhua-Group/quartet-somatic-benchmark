# LCL5 offline IGV review package v0.2.1

This module generates publication-auditable IGV screenshots for the frozen LCL5 pre-manual queue. It uses 1,613 loci and exactly 16 local BAM tracks per locus: LCL5, clean LCL6, LCL7 and LCL8 across NGS/HiFi and linear/CPC1+HPRC1 lanes.

Historical mixed LCL6 BAMs are forbidden. Stage 00 requires the rebuilt clean LCL6 linear BAM and 23 chromosome-specific clean graph BAMs.

## Environment

Set paths through the top-level `config/project.env` and edit a private copy of `config/track_sources.tsv`. Do not commit real local paths. Then load samtools:

```bash
module load samtools/1.15.1
chmod +x run.sh stages/*.sh scripts/*.py
bash -n run.sh stages/*.sh
python3 -m py_compile scripts/*.py
```

## Prepare and verify batches

```bash
./run.sh 00
./run.sh 01
./run.sh status | column -t -s $'\t'
column -t -s $'\t' "$WORK_ROOT/01_batches/batch_manifest.tsv"
```

Stage 00 checks every BAM, index and quickcheck result. Stage 01 must report 1,613 loci and 16 tracks per batch.

## Render in the background

```bash
nohup ./run.sh 02 > igv_review.out 2> igv_review.err &
pid=$!
echo "$pid" > igv_review.pid
disown "$pid"
```

The renderer is restart-safe: rerunning stage 02 skips a batch only when all expected PNGs already exist.

## Monitor

```bash
pid=$(cat igv_review.pid)
ps -p "$pid" -o pid,etime,stat,pcpu,pmem,args || echo PROCESS_FINISHED
./run.sh status | column -t -s $'\t'
tail -n 50 igv_review.err
OUT="$WORK_ROOT"
find "$OUT/01_batches/snapshots" -type f -name '*.png' | wc -l
```

Final success requires `02_offline_render/completed.txt`, 1,613 PNGs, no failed batch, and 16 tracks for every batch.

## Blinding boundary

The reviewer delivery table and batch identifiers contain no truth tier,
reference-specific class, review priority, migration state, or family-resolution
label. Batches use generic `BLINDED.<chrom>.partNN` identifiers. The internal
evidence crosswalk is written to `01_batches/internal/` and **must not** be
delivered to reviewers until both locked decision files have been returned.

The reviewer-facing locus metadata, screenshot paths and blank decision fields
are stored in `01_batches/LCL5.IGV.review_master.tsv`. The controlled internal
provenance key is `01_batches/internal/LCL5.IGV.provenance_key.tsv`.
