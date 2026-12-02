# Contrast Ledger

Check a paired RNA-seq design before fitting it. Contrast Ledger shows the sample in each subject–condition cell, identifies incomplete pairs, and carries the exact contrast and input hashes through a DESeq2 result.

In the seeded example, removing the treated sample for `pair-04` stops the fit and identifies the missing cell. Restoring it lets DESeq2 recover the direction of all 48 planted effects. The complete fixture fit and report took 11.8 seconds with the dependencies installed on the Windows reference machine. [Fixture execution record](release/native-fixture-checks.json)

**[Open the live analysis workbench](https://vxxqv.github.io/contrast-ledger/web/)** · [Open the offline copy](web/index.html) · [Explore the tools](docs/workbench.md) · [Run the two public studies](docs/reproduce.md)

[![Contrast Ledger showing the signed airway contrast and its paired libraries](docs/images/workbench.webp)](web/index.html)

## Open a report

These HTML files open directly in a browser after downloading or cloning the project. Each report includes a downloadable run manifest and its original design audit.

| Case | What to inspect |
| --- | --- |
| [Complete fixture](examples/fixture/report.html) | Compare the accepted and rejected pairing grids side by side. Follow a missing sample to its pair. |
| [Rejected design](examples/missing-pair/report.html) | Inspect the missing treatment and the receipt from the stopped run. |
| [Original airway RNA-seq](examples/airway/report.html) | Follow four matched cell lines from the integer assay through the dexamethasone contrast and sample QC. |
| [Parathyroid cultures at 48 hours](examples/parathyroid/report.html) | Compare DPN with vehicle in four patients after aggregating nine sequencing runs into eight biological samples. |

All three fitted cases include DESeq2, edgeR quasi-likelihood, limma-voom and four leave-one-subject-out refits. The interface links each displayed feature to its counts, contrast and available uncertainty. The cross-study view contains 14,779 shared Ensembl feature IDs. [Study comparison and library measurements](web/downloads/study-tools.zip)

For the broader public experiment, **Culture study design** shows which of 23 biological samples support six comparisons. **Treatment effect profiles** lets you examine one gene across both times and all three treatment contrasts. The [six-fit archive](web/downloads/culture-comparisons.zip) contains every full-precision table. Exact signed Wald rankings for gene-set software are available for the three main cases. [Ranked lists and input receipts](web/downloads/ranked-enrichment-inputs.zip)

## Quickstart

With Python 3.12 or newer, create the seeded counts and validate their pairing. This example runs offline using the Python standard library.

```bash
python scripts/make_fixture.py --out runs/input
python scripts/run_local.py --counts runs/input/counts.tsv --samples runs/input/samples.tsv --source runs/input/source_receipt.json --reference control --target treated --validate-only --outdir runs/validation
```

Open `runs/validation/report/report.html`. Each subject has one control and one treated sample. To see the failure, use both `missing_pair_counts.tsv` and `missing_pair_samples.tsv` from the same fixture folder, and choose a new output directory. The command exits with status `2` and writes the diagnosis.

## Run the fit

Install R 4.6.2, then create the local package library. The checked fit uses Bioconductor 3.24 and DESeq2 1.54.0.

```bash
Rscript --vanilla scripts/install_r_deps.R .cache/r-lib
export R_LIBS_USER="$(cd .cache/r-lib && pwd -P)"
python scripts/verify_native.py --out runs/fixture-check
```

The verification runs the complete paired fit, compares the estimates to a separately constructed DESeq2 fit, and exercises a reversed contrast and an invalid pair. Open `runs/fixture-check/first/report/report.html` and `runs/fixture-check/verification.json`. PowerShell setup, the real-data quickstart and the three-stage Linux workflow are documented in the [reproduction guide](docs/reproduce.md).

## Bring counts

Supply one UTF-8 tab-separated count matrix beginning with `gene_id` and a sample sheet with `sample_id`, `subject_id`, and `condition`. Each subject contributes one matched pair. Explicitly name the reference and target on the command line. Positive log₂ fold changes indicate higher expression in the target after accounting for subject. The main output tables contain gene estimates, sample QC and PCA coordinates. [Input rules and statistical methods](docs/methods.md)

## Release evidence

The [v0.1.1 release notes](release/v0.1.1.md) describe the Nextflow input fix. The four example reports include their original [v0.1.0 execution record](release/v0.1.0.md). Run `python scripts/verify_release.py` from the extracted release to check its file inventory. [Changelog](CHANGELOG.md)

Original software is available under the MIT license. Data and method citations accompany the example. [Source terms](DATA_SOURCES.md) · [Software citation](CITATION.cff) · [License](LICENSE)
