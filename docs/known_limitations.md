# Scope and limitations

Version 1.0 defines **1,191 positive SNVs** and one **2,057,510,287-bp comparison region**. Positive recovery requires an exact somatic PASS allele match without a query-VAF gate. The BED is a comparison boundary, not proof that every unlisted allele is absent. Query-only calls remain unresolved unless independently adjudicated; FP, precision, PPV and F1 must not be inferred from the VCF–BED pair alone.

The benchmark describes the LCL5 reference material, not a tissue mosaicism map. Lot, passage and extraction equivalence are not established for every evaluation dataset; cross-material VAF shifts can affect recovery. The construction range was 5–30% VAF, but absence of arbitrarily rare alleles is not established. The paired linear and graph analyses compare full workflows, not an isolated reference-sequence substitution. Non-estimable detection-limit targets should not be extrapolated.
