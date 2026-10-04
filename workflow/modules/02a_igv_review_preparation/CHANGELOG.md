# v0.2.1

- Removed evidence tiers/queues from reviewer-facing fields and batch IDs.
- Added a separate internal-only provenance key and a blinding regression gate.

# v0.2.0

- Updated the authoritative LCL5 review queue from 1,389 to 1,613 loci.
- Added explicit linear-specific, pangenome-rescued and family-resolution queues.
- Expanded each screenshot from 12 to 16 tracks by adding clean LCL6 NGS linear/graph and HiFi linear/graph evidence.
- Added a hard failure for historical mixed LCL6 BAM paths.
- Removed hard-coded batch counts while retaining exact locus and per-batch track gates.
- Increased the screenshot canvas to 1920 x 1400 and panel height to 1100.

# v0.1.1

- Added reproducible offline IGV rendering under Xvfb.
- Added restart-safe sequential rendering.

# v0.1.0

- Frozen the original 12-track, 1,389-locus review design.
