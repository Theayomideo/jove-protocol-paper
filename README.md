# Spatial Matrisome Profiling of Fibrotic Human Lungs with MatriSpace

This repository contains the scripts used for the MatriSpace protocol on human
idiopathic pulmonary fibrosis (IPF). The protocol demonstrates analysis of an
individual IPF lung section using the web application and a cohort comparison
of four IPF and four healthy control lungs using the R package.

## Data

The processed data are deposited in Zenodo at
[10.5281/zenodo.25796053](https://doi.org/10.5281/zenodo.25796053).

- `IPF_single_section.rds`: the IPF section used in the web workflow, containing
  4,488 spots, the tissue image and cell type annotations.
- `IPF_cohort_MatriSpace.rds`: the cohort object, containing 98,681 spots across
  25 sections from eight lung donors.

The original data were published by Franzén et al. in
[Nature Genetics](https://doi.org/10.1038/s41588-024-01819-2) and are available
through BioStudies under accession
[S-BSST1410](https://www.ebi.ac.uk/biostudies/studies/S-BSST1410).

## Single-section workflow

Open the [MatriSpace web application](https://izzilab-matrispace.share.connect.posit.cloud/)
and upload `IPF_single_section.rds`. Select `dominant_cell_group` as the
annotation and follow protocol section 1. The section is sample
`IPF_4.TD042.B3.1` in the original study.

## Cohort workflow

The analysis uses R 4.6.1, Seurat 5.5.1 and MatriSpace 0.3.0, included here as
`matrispace_0.3.0.tar.gz`.

1. Download the repository files and place `IPF_cohort_MatriSpace.rds` beside
   `cohort_analysis.Rmd`.
2. Open R in this folder and run `source("install.R")`.
3. Run `rmarkdown::render("cohort_analysis.Rmd")`.

The notebook follows protocol section 2 and produces the cohort plots, test
results and R session information. `cohort_helpers.R` contains the donor-level
summaries, permutation tests and figure settings. `cell_matrix_pairs.csv`
contains the 1,297 matrisome pairs (`gene_1`, `gene_2`) used for the
co-expression analysis. `score_matrisome_pair_coexpression()` scores each pair
as the square root of `gene_2` expression in a spot multiplied by the
row-standardized weighted mean of the square root of `gene_1` expression in its
neighbouring spots.

Values are averaged across spots within sections, sections within tissue blocks,
and blocks within lungs. Each lung is one biological replicate. Spatial graphs
use a 120 micrometre radius within each section. Moran's I uses binary neighbour
weights, matching Figure 4C. Pair co-expression uses row-standardized weights.
The two top-ranked pairs are tested against the maximum fold change obtained
after repeating pair selection for all 70 assignments of the eight lungs.

The cohort object holds raw counts and log-normalized data in the `Spatial`
assay and one Visium image per section. The analysis uses the metadata columns
`section`, `block`, `lung` and `condition` (controls coded `control`),
`nCount_Spatial` and `percent_mt` (step 2.4.2), the cell2location proportions
`prop_*` (step 2.6) and `histology` (step 2.8).

On a Windows laptop (AMD Ryzen AI 9 365, 32 GB RAM, R 4.6.1), the notebook ran
in about 10 minutes with a peak memory use of about 10 GB. Matrisome scoring
took 5–10 minutes depending on system load; pair co-expression for the 1,297
pairs took 12 s, ranking 3 s and the selection test under 1 s.

## Rebuilding the cohort object

`build_cohort_object.R` reads the original BioStudies files from this layout:

- `data/spaceranger/<section>/raw_feature_bc_matrix.h5`
- `data/spaceranger/<section>/spatial/tissue_positions_list.csv`
- `data/spaceranger/<section>/spatial/scalefactors_json.json`
- `data/cell2location_habermann2020/<section>_spot_cell_abundances_5pc.csv`
- `data/hs_visium_metadata.tsv`
- `data/hs_visium_merged_histo_annotations.csv`, from `data/misc/` in the original study's repository (https://github.com/lfranzen/spatial-lung-fibrosis; doi:10.5281/zenodo.11193764)

Run `source("build_cohort_object.R")` from the folder containing `data/`.

## Validation

`validation/` contains further analyses of the cohort, run from this folder
after the notebook inputs are in place:

- `cohort_checks.R`: tissue block design, unscaled Figure 4B scores, all
  Figure 5B correlations, the Figure 5C pair screen and Figure 5D selection
  test, Figure 5E section means, the Figure 5F spot selection and step timings.
  It also reads `data/hs_visium_metadata.tsv`.
- `ecm_niches.R`: ECM niches across the cohort, neighbourhood enrichment and
  sensitivity to normalization, spot filtering, niche threshold, neighbour graph
  and the omission of single lungs. It also reads the processed single section
  from the web application export (step 1.10), saved as
  `IPF_single_section_processed.rds`.
- `ecm_niche_figures.R`: Supplementary Figure 2 and the sensitivity plots.

Their output tables are in `validation/tables`.

## MatriSpace

[Package repository](https://github.com/Theayomideo/matrispace) ·
[Web application](https://izzilab-matrispace.share.connect.posit.cloud/) ·
[MatriSpace paper](https://doi.org/10.1242/jcs.264998)
