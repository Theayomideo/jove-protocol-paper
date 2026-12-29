# Reproduction checks

The cohort analysis was rerun with MatriSpace 0.3.0 using the deposited cohort
object and the 1,297 matrisome pairs. `figure_checks.csv` records, for each
panel, the difference between the first 0.3.0 upload and the figure source
values, and the change after the matrisome-pair update described below.

Scores in Figure 4B, Moran's I in Figure 4C and the selected correlations in
Figure 5B agreed with the figure source values within 1.4e-15 in the first
upload. Pair fold changes in Figure 5C and alveolar expression values in
Figure 5F agreed within 2.1e-8. The same 14 pairs were selected, and the
selection-adjusted P value for the two leading pairs is 1/70.

## Matrisome-pair update

The package now uses the matrisome-pair terminology and the canonical matrisome
coverage of the MatriSpace app:

- Pair co-expression functions are `score_matrisome_pair_coexpression()`,
  `get_matrisome_pair_coexpression()`, `find_matrisome_pair_enrichment()` and
  `missing_matrisome_pairs()`. Pair tables use `gene_1` and `gene_2` columns.
  The score is unchanged, so all Figure 5 values are identical.
- The six category signatures exclude F8 and USH2A. This changes ECM
  glycoprotein and ECM regulator scores by at most 5.0e-4 (Figure 4B) and their
  lung-level Moran's I by at most 2.3e-3 (Figure 4C). All other values are
  identical, and every P value is unchanged.
- Figure-style plotting options were added to the package
  (`plot_sample_comparison()`, and colour, label and scale-bar options in
  `plot_heatmap()` and `plot_spatial()`), and `cohort_helpers.R` uses them.

## Package checks

`R CMD check --no-manual --ignore-vignettes` on `matrispace_0.3.0.tar.gz`
(R 4.6.1, Windows) returned Status: OK. Package tests: 1,072 passed, 0 failed,
2 skipped (optional dependencies). `source("test_protocol.R")` passed.
