# Final membership and scoring integration (v0.1.1)

This deterministic module combines locked post-IGV dispositions with the
independent callable release. Membership and scoring eligibility remain
separate: the primary membership set contains 1,558 positive exact alleles,
whereas the primary scoring set is the 1,192 exact REF spans inside shared
linear/graph callable regions. The linear-specific and pangenome-rescued
extensions contain 21/19 and 16/14 membership/scoring alleles, respectively.

The 17 HOLD loci are not positive truth and are removed from benchmark regions;
the single confirmed artifact is not positive truth but is not automatically
converted into a genome-wide negative region. CNV/LOH and SMaHT extreme are
already negative exclusions in callable v0.3.2. Copy state is annotation only.

Run `bash run.sh test`, then `PROJECT_ROOT=/path/to/project bash run.sh all`.
Success requires `FINAL_MEMBERSHIP_INTEGRATION=PASS` and the checksum-gated
release under `05_release_gate/`. See `README_CN.md` for background execution.

