# Changelog

## 0.1.1

- Allow the Nextflow validator to accept an optional source receipt and the report to accept an optional comparison audit. Nextflow 26.10.7 rejected the previous input declarations during process initialization.

## 0.1.0

- Validate paired integer counts, identify incomplete pair cells and preserve the submitted and canonical sample order.
- Fit the declared target-versus-reference DESeq2 contrast after checking model rank. Export gene estimates, sample QC and paired PCA.
- Run a seeded benchmark and the original Bioconductor airway case, with source hashes, fit receipts and independent numerical checks.
- Open the portable accepted, rejected and airway reports and download their audit records offline.
- Provide a three-stage Nextflow DSL2 workflow, a pinned container recipe and a verifier for cold, resumed and rebuilt Linux runs.
- Add the original four-patient parathyroid DPN case, with independently reconstructed technical-run aggregation.
- Compare three paired statistical methods, leave-one-subject-out sensitivity, exact sign flips, gene-family overlaps, effect intervals and signed discovery transitions.
- Inspect full library concentration, normalization sensitivity, exact pairing ranks, custom gene-panel heatmaps and a two-study Ensembl-ID atlas in an offline workbench.
- Exercise the nf-core/differentialabundance 2.0.0 count-object adapter with an accepted paired control and a public unpaired experiment.
- Fit six time-specific parathyroid comparisons. Display each patient grid, technical replicate, signed effect and interval, with an independent reconstruction of all 2,780,492 included count values.
- Compare directional gene ranks across studies and audit every signed discovery in the four whole-pair omissions of each main fit.

[Execution record and limitations](release/v0.1.0.md)
