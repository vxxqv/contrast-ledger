# Reproduce the two demonstrations

Run these commands from the repository root. Use a fresh output directory for each run.

## Native fixture with Python and R

Use Python 3.12 or newer and R 4.6 with Bioconductor 3.24. The installer creates a project library with DESeq2 1.54.0 and jsonlite 2.0.0. Installation needs network access. The fixture checks run locally.

```bash
Rscript --vanilla scripts/install_r_deps.R .cache/r-lib
export R_LIBS_USER="$(cd .cache/r-lib && pwd -P)"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3 -m unittest discover -s tests -v
python3 scripts/verify_native.py --out runs/native-fixture
```

In PowerShell, use the same R installation command and then set the library and run the checks.

```powershell
$env:R_LIBS_USER = (Resolve-Path -LiteralPath .cache/r-lib).Path
$env:OMP_NUM_THREADS = '1'
$env:OPENBLAS_NUM_THREADS = '1'
py -m unittest discover -s tests -v
py scripts/verify_native.py --out runs/native-fixture
```

If Rscript is installed outside your search path, supply its executable via `--rscript` to the Python verification script. The fixture writes the main report to `runs/native-fixture/first/report/report.html` and the rejected run to `runs/native-fixture/broken/report/report.html`. The main report contains both pair grids. `verification.json` preserves the commands' exit results and log names. Each run's `report/run_manifest.json` records model and file provenance.

Exit codes for direct runs are `0` for a completed requested operation, `2` for rejected inputs, and `3` for an execution or reporting failure. A validation-only operation can exit `0` and produce a design receipt. Read its manifest before treating the run as fitted. The native verifier expects the missing-pair case and the incompatible reversed-estimand comparison to exit `2`, and expects R to exit `1` when handed changed canonical bytes.

## Original Bioconductor airway assay

After setting up the R library, fetch the locked archive and export the experiment's original integer count assay. Use `py` in place of `python3` on Windows. The export validates the archive, extracts just the pinned R data member, and checks the expected samples and library sizes. [Airway data package](https://bioconductor.org/packages/3.24/data/experiment/html/airway.html)

```bash
python3 scripts/fetch_airway.py --out .cache/airway
Rscript --vanilla scripts/export_airway.R .cache/airway/airway_1.34.0.tar.gz runs/airway-input
python3 scripts/run_local.py --counts runs/airway-input/counts.tsv --samples runs/airway-input/samples.tsv --source runs/airway-input/source_receipt.json --reference untrt --target trt --outdir runs/airway
Rscript --vanilla tests/check_fit.R runs/airway-input/counts.tsv runs/airway-input/samples.tsv runs/airway/fit/de_results.tsv untrt trt
```

Open `runs/airway/report/report.html`. The pair grid contains four cell-line pairs, and the audit covers eight sample columns and 63,677 raw features. The fitted contrast is `trt` minus `untrt`. The original archive and export stay local. [Data and attribution](../DATA_SOURCES.md)

## Reproduce the parathyroid experiments

The pinned package contains 63,193 integer gene features and 27 original sequencing runs. First reproduce the registered four-patient, 48-hour DPN comparison and its independent baseline.

```bash
python scripts/fetch_airway.py --case parathyroid --out .cache/parathyroid
Rscript --vanilla scripts/export_parathyroid.R .cache/parathyroid/parathyroidSE_1.42.0.tar.gz runs/parathyroid-input
Rscript --vanilla tests/check_parathyroid.R .cache/parathyroid/parathyroidSE_1.42.0.tar.gz runs/parathyroid-input
python scripts/run_local.py --counts runs/parathyroid-input/counts.tsv --samples runs/parathyroid-input/samples.tsv --source runs/parathyroid-input/source_receipt.json --reference Control --target DPN --outdir runs/parathyroid
Rscript --vanilla tests/check_fit.R runs/parathyroid-input/counts.tsv runs/parathyroid-input/samples.tsv runs/parathyroid/fit/de_results.tsv Control DPN
```

Then examine six prespecified within-time treatment comparisons. Three 24-hour control samples and four 48-hour controls are available. OHT versus DPN has four pairs at both times. These fits reuse biological samples across contrasts.

```bash
python scripts/run_culture_panel.py --archive .cache/parathyroid/parathyroidSE_1.42.0.tar.gz --out runs/cultures
Rscript --vanilla tests/check_culture_panel.R .cache/parathyroid/parathyroidSE_1.42.0.tar.gz runs/cultures runs/culture-check.json
python scripts/export_culture_workbench.py --run runs/cultures --baseline runs/parathyroid --verification runs/culture-check.json --out runs/culture-site
```

The independent reconstruction checks the assay separately for every included biological sample. The exporter checks the full 48-hour DPN table against the registered reference fit. All six full-precision model tables and their receipts are in [the treatment archive](../web/downloads/culture-comparisons.zip).

## Inspect robustness and alternative fits

Use the R dependency installer with its `--sensitivity` option for edgeR 5.0.0, limma 4.0.0 and statmod 1.5.2. The following examples use the completed airway directory above. Each output option expects a fresh path.

```bash
Rscript --vanilla scripts/install_r_deps.R .cache/r-lib --sensitivity
Rscript --vanilla scripts/method_sensitivity.R runs/airway/design runs/airway-methods
python scripts/pair_influence.py runs/airway --out runs/airway-omissions
python scripts/refit_decisions.py --case airway runs/airway runs/airway-omissions --out runs/airway-decisions
python scripts/pair_matching.py runs/airway --out runs/airway-pairing.json
python scripts/export_ranked_lists.py --case airway runs/airway --case parathyroid runs/parathyroid --out runs/gsea-ranks
python benchmarks/paired_design.py --out runs/seeded-benchmarks
```

The two-column `.rnk` exchange contains signed finite Wald statistics in descending order and preserves original gene IDs. Exact ties use gene ID order. Match your chosen gene-set collection to the IDs in the archive. [GSEA ranked-list format](https://docs.gsea-msigdb.org/GSEA/Data_Formats/)

## Verify the Nextflow chain on Linux

Use a Linux host, Java 21, the Nextflow 26.10.7 standalone distribution, Git, Python 3.12 or newer and R with the packages above. The standalone distribution SHA-256 is `c54cd4b7be058e8954180b378a8efa6d61085bc433d7d9b06ec2cad2ad6580a6`. Put the verified executable on your search path as `nextflow`, or set `NEXTFLOW_BIN` to its absolute path. [Nextflow download](https://github.com/nextflow-io/nextflow/releases/tag/v26.10.7) · [Nextflow install guide](https://docs.seqera.io/nextflow/install)

```bash
nextflow lint .
bash scripts/verify_nextflow.sh runs/linux-fixture fixture
```

The script runs the complete fixture cold, resumes it with the same work directory, builds it again from a separate work directory, and inspects each trace. It compares the gene results with an independent DESeq2 invocation. It changes one sample-sheet value and requires the failed validation to prevent a fit. The artifact directories contain native HTML workflow execution reports and science reports, trace TSVs, comparisons and any rejection evidence. [Nextflow cache and resume](https://docs.seqera.io/nextflow/cache-and-resume) · [Nextflow reports](https://docs.seqera.io/nextflow/reports)

For the pinned base-image path, use the immutable ID of the locally built image. The verifier builds the fixture only when invoked and runs the analysis stages with network access disabled.

```bash
mkdir -p .cache
docker build --iidfile .cache/contrast-image.id -f containers/Dockerfile .
bash scripts/verify_nextflow.sh runs/linux-docker ci_image "$(cat .cache/contrast-image.id)"
```

If a final image is available in an authorized registry, supply its full `repository@sha256:digest` as the third argument and use the `docker` profile. The manifest records the supplied immutable image reference. The Windows execution receipt covers native Python and R and Nextflow lint. A Linux Nextflow run, Docker build and hosted CI run remain pending.
