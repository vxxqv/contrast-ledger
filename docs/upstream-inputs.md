# Upstream count handoff

## Supported input

The native validator expects one integer count column per biological sample and an explicit subject and condition mapping. Canonicalization preserves those identities while ordering the columns consistently. Technical runs belonging to the same biological sample can be combined only when that mapping is established for the case.

The optional adapter accepts a single DESeqDataSet RDS from the verified nf-core/differentialabundance 2.0.0 layout. Supply its full SHA-256, a sample map and the signed conditions. It extracts the count assay and subjects the export to the same complete-pair checks as native TSVs. [Registered pipeline and test data](../data/nfcore/source.json)

```bash
python scripts/import_nfcore.py --r-object input/experiment.rds --sha256 <source-sha256> --map input/samples.tsv --reference control --target treated --out runs/imported
```

## What the upstream compatibility test established

The public pipeline retained 31,317 rows for 24 samples. The check matched all 751,608 integers in the result object to the distributed count input by feature and sample identity. The deposited metadata identifies 24 distinct animals. Supplying these genuine subject identities correctly stops the paired analysis with `INCOMPLETE_PAIR` and exit 2. An independently generated, genuinely paired DESeqDataSet exercises the accepted adapter path. [Observed upstream receipt](../release/nfcore-compatibility.json)

Only the registered count-object layout and explicit mapping have been exercised. The two public fitted examples bypass the adapter and start with the original Bioconductor assays. [Reproduction commands](reproduce.md)
