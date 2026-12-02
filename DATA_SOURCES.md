# Data sources and terms

## Generated paired fixture

`scripts/make_fixture.py` generates 240 artificial features for eight artificial samples using seed 4107. It writes expected directions and the hashes of both input tables. The companion case removes one treated sample from its matched count and sample tables so the pair validator can isolate the missing-pair error. The fixture and its small example report were created for Contrast Ledger.

## Bioconductor airway case

Himes BE, Jiang X, Wagner P, et al. (2014). *RNA-Seq Transcriptome Profiling Identifies CRISPLD2 as a Glucocorticoid Responsive Gene that Modulates Cytokine Function in Airway Smooth Muscle Cells.* PLOS ONE 9(6), e99625. [Paper](https://doi.org/10.1371/journal.pone.0099625) · [GEO GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778)

The exported matrix is the `counts` assay from Bioconductor `airway` 1.34.0. The package credits Michael Love and declares the LGPL. Its vignette describes how the experiment was assembled. The upstream package and dataset retain their own terms. [Package and license](https://bioconductor.org/packages/3.24/data/experiment/html/airway.html) · [Package DOI](https://doi.org/10.18129/B9.bioc.airway) · [Construction vignette](https://bioconductor.org/packages/release/data/experiment/vignettes/airway/inst/doc/airway.html)

The lock records the 24,756,330-byte archive, published MD5, verified SHA-256, serialized assay member, and the original Ensembl gene identifiers. It also maps run IDs to GEO sample IDs, matching cell lines and dexamethasone conditions. `scripts/fetch_airway.py` checks the downloaded archive. The R export verifies the archive and the inner assay hashes and writes a local source receipt. [Source lock](data/airway/source.json)

Generated sample reports and results carry their source attribution. The original count archive and its extracted tables are cached locally. NCBI's policy describes repository data access and the scope of third-party rights. [NCBI data usage policy](https://www.ncbi.nlm.nih.gov/home/about/policies/)

## Parathyroid cultures at 48 hours

Haglund and colleagues deposited the original primary parathyroid culture experiment as GSE37211. The Bioconductor 3.19 archive of parathyroidSE 1.42.0 (package license LGPL) contains the gene-level integer assay. The source lock records the SHA-256 of the archive, the serialized assay and the two exported tables. The selected contrast is DPN minus control at 48 hours. Two technical runs for biological sample GSM913893 are summed before fitting. The result covers four distinct patients, each contributing one matched pair. [Original study](https://doi.org/10.1210/jc.2012-2484) · [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE37211) · [Package](https://doi.org/10.18129/B9.bioc.parathyroidSE) · [Source lock](data/parathyroid/source.json)

## Gene symbols, families and compatibility inputs

The HUGO Gene Nomenclature Committee supplies the pinned approved symbol and gene-family file. Annotation uses exact Ensembl references and preserves the original feature ID. Unmapped or ambiguous features remain identifiable in the fit. HGNC places no restrictions on access to or use of its supplied data. [HGNC source, version and terms](data/annotations/source.json)

The upstream compatibility example uses the registered nf-core/differentialabundance 2.0.0 public result object and matching test data. The repository ships a verification receipt. Source files are obtained separately under the linked upstream terms. [Source and terms](data/nfcore/source.json) · [Observed compatibility](release/nfcore-compatibility.json)
