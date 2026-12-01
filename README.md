# Contrast Ledger

Check a paired RNA-seq design before fitting it. Contrast Ledger shows the sample in each subject–condition cell, identifies incomplete pairs, and carries the exact contrast and input hashes through a DESeq2 result.

In the seeded example, removing the treated sample for `pair-04` stops the fit and identifies the missing cell. Restoring it lets DESeq2 recover the direction of all 48 planted effects. The complete fixture fit and report took 13.2 seconds with the dependencies installed on the Windows reference machine. [Fixture execution record](release/native-fixture-checks.json)

## Open a report

These HTML files open directly in a browser after downloading or cloning the project. Each report includes a downloadable run manifest and its original design audit.

| Case | What to inspect |
| --- | --- |
| [Complete fixture](examples/fixture/report.html) | Compare the accepted and rejected pairing grids side by side. Follow a missing sample to its pair. |
| [Rejected design](examples/missing-pair/report.html) | Inspect the missing treatment and the receipt from the stopped run. |
| [Original airway RNA-seq](examples/airway/report.html) | Follow four matched cell lines from the integer assay through the dexamethasone contrast and sample QC. |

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

The local v0.1.0 record includes executed native checks, the checks awaiting a Linux runner and a source-file inventory. Run `python scripts/verify_release.py` from a release checkout to verify the files. [Release notes](release/v0.1.0.md) · [Changelog](CHANGELOG.md)

Original software is available under the MIT license. Data and method citations accompany the example. [Source terms](DATA_SOURCES.md) · [Software citation](CITATION.cff) · [License](LICENSE)
