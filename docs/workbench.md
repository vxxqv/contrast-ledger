# Explorations in the workbench

Open [the offline workbench](../web/index.html) after extracting the checkout. The study picker switches between two public experiments and a generated case with known effects. The feature picker accepts an exact identifier or a uniquely matched annotation. The downloaded result tables preserve the original experimental identifiers.

| Scientific question | Views and evidence |
| --- | --- |
| Can the model estimate the requested contrast? | **Design debugger** displays the complete subject × condition grid, accepts edited sample sheets and local counts, and names the row or missing cell behind a rejection. Compare the repaired example and download the current design. |
| Are subject identities supported by the expression profiles? | **Sample structure** shows the paired PCA, depth ratios and correlation matrix. **Pairing similarity** ranks all 24 one-to-one assignments for each four-pair study. Inspect raw log-expression or centered high-variance gene profiles. Study metadata supplies the biological identities. |
| Is the result driven by library composition? | **Library composition** measures complete original libraries, including zero-count genes. Inspect Lorenz curves, detected features, concentration in the top genes, Gini and effective feature count. **Normalization sensitivity** uses three centered library scales for the same gene and subjects. |
| What changed for a particular gene? | **Gene explorer** links raw or normalized counts, signed fitted effects and sample pairs. **Gene panel heatmap** draws up to 32 chosen genes in sample, row-standardized or within-pair coordinates and exports the displayed matrix. |
| How do model and filtering choices affect discovery? | **Fit diagnostics**, **Method agreement**, **Discovery sets**, **Signed method changes** and **Effect intervals** connect p-value distributions, effect sizes, finite adjusted-p denominators and per-gene transitions. Every row in a signed decision table belongs to a single category. |
| Could one subject control the result? | **Pair influence** compares the full estimate with an actual refit leaving out each complete pair. **Exact sign flips** enumerates the 16 assignments for a single four-pair expression contrast. **Variance components** and **Gene relationships** describe variation within and across pairs. |
| Which features connect to biological annotations? | **Gene-set tests** uses registered HGNC gene families or an uploaded set. The tested background comes from the fitted and eligible genes. Inspect overlaps, the adjustment universe and unresolved names. |
| What do two distinct biological experiments have in common? | **Cross-study atlas** joins the four-donor airway and four-patient parathyroid fits by exact Ensembl ID. It shows effect density, threshold-specific discoveries and missing adjusted values. The two tissues, interventions and contrasts differ. A shared identifier permits comparison but does not establish replication. |
| Which evidence supports a result? | **Run comparison** compares estimands, canonical hashes, settings and receipts. **Benchmarks** includes six seeded stress cases and a planted single-pair sensitivity check. **Evidence & exports** provides original fit tables and an offline SHA-256 file check. |

## Try three short investigations

1. In **Design debugger**, choose the missing-treatment sheet. Find the empty cell, inspect the issue code, restore the complete example and run the preview. Open the [persisted rejection](../examples/missing-pair/report.html) to see the same failure from the Python validator.
2. In the airway study, inspect one gene in **Pair influence**. Find the subject whose omission moves the estimate farthest. Open **Exact sign flips** for that gene and compare the descriptive paired statistic with the model estimate.
3. Switch to the parathyroid study and open **Library composition**. Select `GSM913893`, whose counts combine two technical sequencing runs from one biological sample. Then open **Cross-study atlas**, choose discoveries called in both, and examine the reduced count and the denominator eligible for both adjusted p-values.

## Explore the public treatment data

[![The patient-by-treatment grid and technical runs in the parathyroid cultures](images/cultures.webp)](../web/index.html#cultures)

1. Under **Culture study design**, select 24-hour DPN versus control. Locate the missing control for patient 4. Switch to OHT versus DPN and watch the same patient become eligible. **Treatment effect profiles** displays the signed fitted estimate and interval for one gene in all six comparisons. Download the individual estimates or the original full-precision model tables.
2. Under **Refit discovery stability**, start with the 4,100 signed airway discoveries. When each complete pair is omitted in turn, 2,057 retain both their sign and their adjusted significance in every refit. Filter for a changed category to trace the underlying genes, including those absent after filtering.
3. Under **Cross-study rank overlap**, select the highest airway effects and lowest parathyroid effects. Select a cell to change the two tail sizes independently and export the exact shared genes. Both rankings use the same eligible gene universe and break ties by stable gene ID. [Two-study evidence](../web/downloads/study-tools.zip)

## Statistical interpretation

**Treatment gene panels** accepts up to 32 identifiers or mapped symbols. Each row compares a gene across all six culture fits. Try one of the individual profile genes, add a second and export the underlying estimates, standard errors, adjusted p-values and patient counts. Unknown symbols are identified separately and repeated names resolve to a single gene. [Open the panel](../web/index.html#treatmentpanel)

The discovery threshold applies within the named method. DESeq2, edgeR quasi-likelihood and limma-voom fit the same signed paired design and common prefilter with their respective normalization and uncertainty models. A missing adjusted p-value remains missing through filtering and export. Pointwise Wald intervals describe per-gene uncertainty under the DESeq2 fit. The sign-flip analysis uses within-pair log-normalized differences, so its statistic differs from the fitted coefficient. With four pairs, the 16 signs limit resolution.

A Gini or Lorenz result is based on all submitted counts. The paired similarity diagnostic uses the filtered expression table and DESeq2 factors. Its rank changes with the feature profile, treatment response and subject structure. A high alternative score is a reason to inspect the recorded metadata. The tool leaves the registered design intact. [Model and input rules](methods.md)

## Check the offline interface

Install Playwright 1.65.2 and Chromium, then run the interface tests from the project root. The first command exercises the tools with networking disabled. The second validates the audit script's SHA-256 and checks every workbench view and example report. The JSON lists automated findings and rules that need human judgment.

```bash
python -m pip install playwright==1.65.2
python -m playwright install chromium
python tests/browser_workbench.py
python tests/check_accessibility.py --fetch-axe --width 390 --width 1366 --out accessibility.json
```
