# Methods

## Input contract

The counts TSV is UTF-8 with `gene_id` as its first header and one additional column per sample. Feature IDs and sample IDs must be unique, printable and free of surrounding whitespace. A count token contains base-10 digits and fits a signed R integer. Leading zeros are accepted. A decimal suffix, scientific notation, negative sign, empty value or missing cell fails validation. The sample TSV has exactly `sample_id`, `subject_id` and `condition` headings in any order.

Each subject contributes one sample to each explicitly named condition. Matching uses the sample ID, so input column order and sheet row order may differ. Unknown conditions, incomplete or repeated pair cells, empty libraries and mismatched sample sets fail the design gate. A minimum of two subjects supplies positive residual degrees of freedom in this model. Condition labels use 1–80 ASCII letters, digits, dots, dashes or underscores, beginning with a letter or digit.

Canonical tables use LF endings. Feature IDs sort lexically. Sample rows and count columns sort by subject, then reference before target. The audit records both incoming orders, the canonical order and any mismatches. A rejected design preserves the audit and the pair grid. Fitting requires an accepted audit and R rechecks the identities and pair cardinality.

## Estimand and fit

The design is `~ subject_id + condition`. R constructs the model matrix, checks full rank and requires positive residual degrees of freedom. The fit maps supplied subject IDs to distinct R labels and assigns the two condition levels the internal names `reference` and `target`. This preserves grouping when original labels contain punctuation that R would otherwise collapse into one coefficient name. Every returned log₂ fold change estimates **target minus reference**, using `results(dds, contrast = c("condition", "target", "reference"))`. The fit summary records the mapping to the original labels, which also appear in the audit, QC and report. [DESeq2 vignette](https://bioconductor.org/packages/3.24/bioc/vignettes/DESeq2/inst/doc/DESeq2.html)

The input is the raw integer assay. A feature enters the fit when at least two samples have counts of at least ten. DESeq2 1.54.0 uses median-of-ratios size factors, a requested parametric dispersion trend and a Wald test with zero log₂ fold-change threshold. The fit records the trend actually used if DESeq2 switches its dispersion method. The run disables outlier count replacement and applies Cook’s cutoff at the 99th percentile of the F distribution with model rank and residual degrees of freedom as parameters. Independent filtering uses an examination threshold of 0.05, with Benjamini–Hochberg adjusted p-values. No fold-change shrinkage is applied. [DESeq2 method](https://doi.org/10.1186/s13059-014-0550-8)

## Results and sample diagnostics

`de_results.tsv` retains the fitted features in lexical gene-ID order. Its fields are `gene_id`, `baseMean`, `log2FoldChange`, `lfcSE`, `stat`, `pvalue` and `padj`. The literal `NA` marks a missing statistic. An adjusted p-value can be unavailable after filtering or when the underlying test has no p-value. The report gives missing-value counts and displays the first 12 rows with adjusted p-values.

Sample QC records the original gene-count total, the retained-feature total and the fitted size factor. PCA uses centered, unscaled `log2(normalized count + 1)` values for up to 500 nonconstant retained features with highest variance. Gene ID resolves variance ties. The sign of each displayed axis is chosen so that its largest-magnitude loading is positive. The score table is the numerical artifact. The optional embedded PNG connects samples from each subject to support visual inspection.

## What the two demonstrations establish

The generated fixture has engineered directions and negative controls. Its recovered signs check software behavior under the generator. The public airway case uses four human airway smooth-muscle cell lines and their paired dexamethasone exposure. Its counts come from the original Bioconductor `airway` assay and retain the Ensembl identifiers in the package. The fitted contrast describes these samples and this model. It provides an analysis example for the published experiment. [Airway package and construction vignette](https://bioconductor.org/packages/release/data/experiment/vignettes/airway/inst/doc/airway.html) · [Himes et al.](https://doi.org/10.1371/journal.pone.0099625)

## Reproducibility receipts

The design audit hashes the raw TSVs and the canonical inputs. R verifies the canonical SHA-256 values before and after loading the tables. The report independently compares the fit receipt and design audit. Result TSVs use UTF-8 identifiers and retain round-trip floating-point precision. The run manifest records source provenance, code-file hashes, revision, runtime and image information where supplied. Its scientific fingerprint covers the canonical SHA-256 digests, explicit contrast, model and settings. Timestamps, paths, tool versions and plot bytes sit outside that fingerprint. The comparison script checks those scientific definitions first, then matches result rows by ID, compares count totals exactly and evaluates floating-point fields using relative tolerance `1e-7` and absolute tolerance `1e-8`.
