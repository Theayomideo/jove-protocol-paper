# Cohort checks: tissue block design, unscaled Figure 4B scores, all Figure 5B correlations, the
# Figure 5C pair screen and Figure 5D selection test, section means for Figure 5E, the Figure 5F
# spot selection, and runtime of the main steps.
# Run from the repository folder after source("install.R"), with IPF_cohort_MatriSpace.rds in it and
# data/hs_visium_metadata.tsv from the original study (see README). Tables are written to
# validation/tables/cohort_checks.

suppressPackageStartupMessages({library(Seurat); library(matrispace)})
stopifnot(exists("score_matrisome_pair_coexpression", asNamespace("matrispace")))
repo <- "."
source(file.path(repo, "cohort_helpers.R"))
out <- "validation/tables/cohort_checks"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
save_csv <- function(x, name) write.csv(x, file.path(out, paste0(name, ".csv")), row.names = FALSE)
timing <- list()
timed <- function(name, expr) {
  gc(reset = TRUE); t <- system.time(v <- force(expr))[["elapsed"]]
  timing[[name]] <<- data.frame(step = name, seconds = t, max_r_mb = sum(gc()[, 6]))
  v
}

obj <- readRDS("IPF_cohort_MatriSpace.rds")
md0 <- obj[[]]

# ---------------------------------------------------------------- design: blocks and fibrosis grade
meta <- read.delim("data/hs_visium_metadata.tsv", check.names = FALSE)
meta <- meta[meta$sample_id %in% unique(md0$section), ]
spots <- as.data.frame(table(section = md0$section))
design <- merge(meta[, c("sample_id", "subject_alias", "tissue_alias", "B_tissue_selection",
                         "fibrotic_extent_score_by_pathologist_0-3", "condition")],
                spots, by.x = "sample_id", by.y = "section")
save_csv(design[order(design$condition, design$subject_alias, design$B_tissue_selection), ], "design")

# ---------------------------------------------------------------- 2.2-2.3 scores (Figure 4B)
obj <- timed("score_matrisome", score_matrisome(obj, include = list_matrisome_signatures(level = "category")$key,
                                                 assay = "Spatial"))
scores <- t(as.matrix(get_matrisome_scores(obj))); colnames(scores) <- gsub("-", "_", colnames(scores))
obj <- AddMetaData(obj, as.data.frame(scores))
cats <- c("collagens", "proteoglycans", "ecm_glycoproteins", "ecm_regulators", "secreted_factors",
          "ecm_affiliated_proteins")
lung_scores <- summarise_by_lung(obj, cats)
s4b <- permutation_test(lung_scores, cats)
s4b$ratio <- s4b$mean_ipf / s4b$mean_control
save_csv(s4b, "fig4b_unscaled")
save_csv(lung_scores, "fig4b_lung_scores")

# ---------------------------------------------------------------- 2.4 graph
obj <- timed("build_spatial_graph", build_spatial_graph(obj, method = "radius", radius = 120,
                                                        coordinate_units = "um", graph_name = "ring1"))

# ---------------------------------------------------------------- 2.6 colocalisation (Figure 5B)
cell_types <- grep("^prop_", colnames(obj[[]]), value = TRUE)
coloc <- colocalisation(obj, features = c(cell_types, "collagens"))
pair_cols <- grep("~", colnames(coloc$sample), value = TRUE)
pair_cols <- pair_cols[!duplicated(apply(do.call(rbind, strsplit(pair_cols, "~")), 1,
                                         function(p) paste(sort(p), collapse = "~")))]
all5b <- permutation_test(coloc$sample, pair_cols)
save_csv(all5b, "fig5b_all_pairs")
sel5b <- c("prop_AT1~prop_AT2", "prop_Myofibroblasts~prop_HAS1_High_Fibroblasts", "collagens~prop_AT1")
save_csv(permutation_test(coloc$sample, sel5b), "fig5b_selected")

# ---------------------------------------------------------------- 2.7 matrisome pairs (Figure 5C,D)
pairs <- read.csv(file.path(repo, "cell_matrix_pairs.csv"))
obj <- timed("score_matrisome_pair_coexpression",
             score_matrisome_pair_coexpression(obj, pairs = pairs, graph = "ring1", assay = "Spatial"))
top <- timed("rank_pairs", rank_pairs(obj, min_coexpression = 0.05, max_per_gene_1 = 2, max_per_gene_2 = 3))
sel <- timed("selection_test", selection_test(top, pairs = top$pairs[1:2]))

all <- top$all; pc <- setdiff(names(all), c("lung", "condition"))
X <- as.matrix(all[, pc]); ok <- colSums(is.na(X)) == 0   # 3 CCL4L1 pairs are missing in some lungs
ctrl <- X[all$condition == "control", ok]; ipf <- X[all$condition != "control", ok]
up <- apply(ipf, 2, min) > apply(ctrl, 2, max); down <- apply(ipf, 2, max) < apply(ctrl, 2, min)
expr <- pmax(colMeans(ctrl), colMeans(ipf)) > 0.05
lfc <- log2((colMeans(ipf) + 1e-3) / (colMeans(ctrl) + 1e-3))
ranked <- top$stats$pair
skipped <- setdiff(ranked[seq_len(match(tail(top$pairs, 1), ranked))], top$pairs)
screen <- data.frame(step = c("pairs in list", "pairs with a score in every lung", "pairs missing in at least one lung",
  "complete separation, either direction", "  IPF higher in every lung", "  IPF lower in every lung",
  "IPF higher in every lung and a group mean > 0.05 (screen)", "  of these, log2 fold change > 0",
  "ranked candidates examined to fill 14", "chosen after repeated-gene caps"),
  n = c(nrow(pairs), sum(ok), sum(!ok), sum(up | down), sum(up), sum(down), sum(up & expr),
        sum(up & expr & lfc > 0), match(tail(top$pairs, 1), ranked), length(top$pairs)))
save_csv(screen, "fig5c_screen")
save_csv(data.frame(rank = match(top$pairs, ranked), pair = top$pairs,
                    lfc = top$stats$lfc[match(top$pairs, ranked)]), "fig5c_chosen")
save_csv(data.frame(rank = match(skipped, ranked), pair = skipped), "fig5c_skipped_by_caps")
save_csv(data.frame(sel, n_separating = attr(sel, "n_separating"), null_median = attr(sel, "null_median"),
                    null_second_largest = attr(sel, "null_max")), "fig5d_selection_test")

# ---------------------------------------------------------------- 2.7.4 section choice (Figure 5E)
obj <- add_pair_score(obj, pair = "COMP__ITGAV")
f5e <- c("COMP__ITGAV", "prop_Myofibroblasts", "prop_AT1", "collagens")
sec <- aggregate(obj[[]][, f5e], obj[[]][, design_cols], mean)
save_csv(sec[order(sec$condition, sec$lung, sec$section), ], "fig5e_section_means")
save_csv(summarise_by_lung(obj, f5e), "fig5e_lung_means")

# ---------------------------------------------------------------- 2.8 normal-appearing alveoli (Figure 5F)
md <- obj[[]]
hist_tab <- as.data.frame.matrix(table(md$section, addNA(md$histology)))
hist_tab$section <- rownames(hist_tab)
hist_tab <- merge(unique(md[, design_cols]), hist_tab, by = "section")
save_csv(hist_tab, "histology_by_section")
alv <- md$histology %in% "Normal Alveolar and Other"
f5f_sec <- aggregate(list(spots = alv), md[, design_cols], sum)
f5f_sec <- f5f_sec[f5f_sec$spots > 0, ]
f5f_lung <- aggregate(cbind(sections = 1, spots) ~ lung + condition, f5f_sec, sum)
save_csv(f5f_sec, "fig5f_sections"); save_csv(f5f_lung, "fig5f_lungs")
alv_obj <- subset(obj, cells = colnames(obj)[alv])
alv_expr <- summarise_by_lung(alv_obj, c("COMP", "CTHRC1"))
save_csv(permutation_test(alv_expr, c("COMP", "CTHRC1")), "fig5f_tests")

rt <- do.call(rbind, timing)
if (requireNamespace("ps", quietly = TRUE)) {
  m <- ps::ps_memory_info()
  rt <- rbind(rt, data.frame(step = "process peak working set", seconds = NA,
                             max_r_mb = unname(m[["peak_wset"]]) / 2^20))
}
save_csv(rt, "runtime")
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
cat("done\n")
