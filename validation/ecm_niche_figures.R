# Supplementary Figure 2 and the sensitivity analyses, from the tables written by ecm_niches.R.
# Run from the repository folder. Figures are written to validation/figures.

suppressPackageStartupMessages({library(ggplot2); library(patchwork)})
if (.Platform$OS.type == "windows") windowsFonts(Arial = windowsFont("Arial"))
source("cohort_helpers.R")

tab_dir <- "validation/tables/ecm_niches"
res <- function(n) read.csv(file.path(tab_dir, paste0(n, ".csv")), check.names = FALSE)
fig_dir <- "validation/figures"; dir.create(fig_dir, showWarnings = FALSE)
cats <- c("collagens", "proteoglycans", "ecm_glycoproteins",
          "ecm_regulators", "secreted_factors", "ecm_affiliated_proteins")

niche_cols <- c(interstitial = "#2B9E2B", basement = "#6A3D9A", unassigned = "#7F7F7F")
niche_labs <- c(interstitial = "Interstitial ECM", basement = "Basement membrane",
                unassigned = "Unassigned")
lung_lab <- function(x) sub("^IPF_", "IPF ", sub("^HC_", "Control ", x))
fmt_p <- function(p) ifelse(p < 0.001, "P < 0.001", sprintf("P = %.3f", p))
minus <- function(x) sub("^-", "\u2212", as.character(x))  # true minus sign, as in the main figures
p_expr <- function(p) ifelse(p < 0.001, "italic(P) < 0.001", sprintf('italic(P) == "%.3f"', p))

theme_fig <- theme_classic(base_size = 7, base_family = "Arial") +
  theme(axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3),
        axis.text = element_text(colour = "black", size = 6.5), legend.key.size = unit(7, "pt"),
        legend.text = element_text(size = 6.5), legend.title = element_text(size = 6.5),
        strip.background = element_blank(), strip.text = element_text(size = 7),
        plot.title = element_text(size = 7, hjust = 0.5), plot.tag = element_text(size = 9, face = "bold"))

# Lung-level box plot by condition with points, as in the main figures.
box_by_condition <- function(df, y, title, p, ylab) {
  df$condition <- factor(df$condition, c("control", "IPF"))
  ggplot(df, aes(condition, .data[[y]], fill = condition)) +
    geom_boxplot(width = 0.55, linewidth = 0.3, outlier.shape = NA, coef = Inf) +
    geom_point(shape = 21, fill = "white", size = 1.4, stroke = 0.35,
               position = position_jitter(width = 0.12, seed = 1)) +
    scale_fill_manual(values = condition_colours, labels = condition_labels, guide = "none") +
    scale_x_discrete(labels = condition_labels) +
    labs(x = NULL, y = ylab, title = paste0(title, "\n", fmt_p(p))) + theme_fig
}

# ------------------------------------------------------------------ Supplementary Figure 2
maps <- readRDS(file.path(tab_dir, "niche_map_data.rds"))
frac_sec <- res("niche_fractions_per_section")
frac_lung <- res("niche_fractions_per_lung")
# One section per lung: the section whose interstitial fraction is closest to the lung's value.
pick <- sapply(frac_lung$lung, function(l) {
  s <- frac_sec[frac_sec$lung == l, ]
  s$section[which.min(abs(s$interstitial - frac_lung$interstitial[frac_lung$lung == l]))]
})
half <- max(sapply(pick, function(s) {
  m <- maps[maps$section == s, ]; max(diff(range(m$x)), diff(range(m$y)))
})) / 2 + 60
map_panel <- function(l) {
  m <- maps[maps$section == pick[[l]], ]
  cx <- mean(range(m$x)); cy <- mean(range(m$y))
  p <- ggplot(m, aes(x, y, colour = niche)) + geom_point(size = 0.55, stroke = 0) +
    scale_colour_manual(values = niche_cols, labels = niche_labs, name = NULL, drop = FALSE) +
    coord_equal(xlim = cx + c(-half, half), ylim = cy + c(-half, half), expand = FALSE) +
    labs(title = lung_lab(l)) + theme_void(base_size = 7, base_family = "Arial") +
    theme(plot.title = element_text(size = 6.5, hjust = 0.5), legend.position = "none")
  if (l == tail(names(pick), 1))  # 1 mm scale bar in the last map (coordinates are true um)
    p <- p + annotate("segment", x = cx + half - 1100, xend = cx + half - 100,
                      y = cy - half + 120, yend = cy - half + 120, linewidth = 0.6, colour = "black") +
      annotate("text", x = cx + half - 600, y = cy - half + 500, label = "1 mm", size = 6.5 / .pt,
               family = "Arial")
  p
}
pA <- wrap_plots(lapply(names(pick), map_panel), nrow = 2)
legend_df <- data.frame(niche = factor(names(niche_cols), names(niche_cols)), x = 1:3, y = 1)
pA_leg <- ggplot(legend_df, aes(x, y, colour = niche)) + geom_point(size = 2) +
  scale_colour_manual(values = niche_cols, labels = niche_labs, name = NULL) +
  theme_void(base_size = 7, base_family = "Arial") +
  theme(legend.position = "bottom", legend.text = element_text(size = 6.5))
pA_leg <- cowplot::get_legend(pA_leg)

long <- reshape(frac_lung[, c("lung", "condition", names(niche_cols))], direction = "long",
                varying = names(niche_cols), v.names = "fraction", timevar = "niche",
                times = names(niche_cols), idvar = "lung")
long$niche <- factor(long$niche, rev(names(niche_cols)))
long$lung <- factor(lung_lab(long$lung), lung_lab(frac_lung$lung))
pB <- ggplot(long, aes(lung, 100 * fraction, fill = niche)) + geom_col(width = 0.75) +
  scale_fill_manual(values = niche_cols, labels = niche_labs, guide = "none") +
  scale_y_continuous(expand = c(0, 0), limits = c(0, 100.5)) +
  labs(x = NULL, y = "Spots (%)") + theme_fig +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

nh <- res("nhood_enrichment_per_lung"); nh_t <- res("nhood_enrichment_tests")
nh_pairs <- c("interstitial~interstitial", "interstitial~basement", "interstitial~unassigned")
nh_titles <- c("Interstitial–\ninterstitial", "Interstitial–\nbasement membrane", "Interstitial–\nunassigned")
# P value above a bracket between the groups, as in Figures 4C and 5B.
p_bracket <- function(y, label) {
  rng <- diff(range(c(y, 0))); yb <- max(y) + 0.1 * rng
  tick <- 0.03 * rng
  list(annotate("segment", x = c(1, 1, 2), xend = c(2, 1, 2), y = c(yb, yb, yb), yend = c(yb, yb - tick, yb - tick),
                linewidth = 0.3),
       annotate("text", x = 1.5, y = yb + 0.05 * rng, label = label, parse = TRUE, size = 6.5 / .pt,
                family = "Arial", vjust = 0),
       scale_y_continuous(expand = expansion(mult = c(0.05, 0.25)), labels = minus))
}
pD <- wrap_plots(lapply(seq_along(nh_pairs), function(i) {
  f <- nh_pairs[i]; t <- nh_t[nh_t$feature == f, ]
  box_by_condition(nh, f, nh_titles[i], t$p_value, if (i == 1) expression(Enrichment~italic(z)*"-score") else NULL) +
    labs(title = nh_titles[i]) + p_bracket(nh[[f]], p_expr(t$p_value)) +
    geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.25, colour = "grey50")
}), nrow = 1)

# Cell-type composition of the interstitial ECM niche in each IPF lung (controls have too few
# interstitial ECM spots): mean proportion in interstitial ECM minus unassigned spots.
comp <- res("niche_composition_per_lung")
comp <- comp[comp$condition == "IPF", ]
props <- grep("^prop_", names(comp), value = TRUE)
comp_long <- data.frame(lung = factor(rep(lung_lab(comp$lung), length(props)), lung_lab(comp$lung)),
                        cell = factor(rep(nice_label(props), each = nrow(comp)), rev(nice_label(props))),
                        value = unlist(comp[, props], use.names = FALSE))
lim <- ceiling(max(abs(comp_long$value)))
pC <- ggplot(comp_long, aes(lung, cell, fill = value)) + geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = minus(sprintf("%.1f", value))), size = 6 / .pt, family = "Arial") +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", limits = c(-lim, lim),
                       breaks = c(-lim, 0, lim), labels = minus, name = "\u0394 vs unassigned (pp)") +
  scale_x_discrete(position = "top") + labs(x = NULL, y = NULL) + theme_fig +
  theme(axis.line = element_blank(), axis.ticks = element_blank(), legend.position = "bottom",
        legend.key.width = unit(16, "pt"), legend.key.height = unit(5, "pt"),
        legend.title = element_text(size = 6.5, vjust = 1)) +
  guides(fill = guide_colourbar(title.position = "left", ticks = FALSE))

fig2 <- wrap_elements(pA) / wrap_elements(pA_leg) /
  (wrap_elements(pB) | wrap_elements(pC)) / wrap_elements(pD) +
  plot_layout(heights = c(2.2, 0.15, 1.45, 1.3)) +
  plot_annotation(tag_levels = list(c("A", "", "B", "C", "D"))) &
  theme(plot.tag = element_text(size = 9, face = "bold", family = "Arial", hjust = 0, vjust = 1),
        plot.tag.position = c(0, 1))
ggsave(file.path(fig_dir, "Supplementary_Figure_2.pdf"), fig2, width = 512 / 72, height = 8.2,
       device = cairo_pdf)
ggsave(file.path(fig_dir, "Supplementary_Figure_2.png"), fig2, width = 512 / 72, height = 8.2, dpi = 300)

# ------------------------------------------------------------------ Sensitivity analyses
nm <- res("sensitivity_normalisation_niches")
ns <- res("sensitivity_normalisation_scores")
ns$category <- factor(nice_label(gsub("-", "_", ns$category)), rev(nice_label(cats)))
p3A <- ggplot(ns, aes(spearman_rho, category)) + geom_col(fill = "grey70", width = 0.6) +
  geom_text(aes(label = sprintf("%.2f", spearman_rho)), hjust = -0.15, size = 6.5 / .pt, family = "Arial") +
  scale_x_continuous(limits = c(0, 1.12), breaks = c(0, 0.5, 1), expand = c(0, 0)) +
  labs(x = "Spearman's \u03c1", y = NULL, title = "Normalization",
       subtitle = sprintf("Niche agreement %.1f%%, \u03ba = %.2f",
                          nm$agreement_pct[1], nm$kappa[1])) + theme_fig +
  theme(plot.subtitle = element_text(size = 6.5, hjust = 0.5))

qc <- res("sensitivity_qc")
qc_labs <- c("500\n25%", "1,000\n15%", "2,000\n10%")
qc$label <- factor(qc_labs[match(qc$qc, c("Baseline", "Moderate", "Strict"))], qc_labs)
p3B <- ggplot(qc, aes(label, interstitial_diff_pp)) + geom_col(fill = condition_colours[["IPF"]], width = 0.6) +
  geom_text(aes(label = p_expr(interstitial_p)), parse = TRUE, vjust = -0.4, size = 6 / .pt, family = "Arial") +
  geom_text(aes(label = sprintf("%.0f%% spots", retained_pct)), vjust = -2.1, size = 6 / .pt, family = "Arial") +
  scale_y_continuous(limits = c(0, max(qc$interstitial_diff_pp) * 1.35), expand = c(0, 0)) +
  labs(x = "Minimum UMI / maximum mt", y = "\u0394 interstitial ECM spots (pp)", title = "Spot QC filter") +
  theme_fig

th <- res("sensitivity_threshold")
th_long <- rbind(data.frame(threshold = th$threshold, pct = th$interstitial_control_pct, condition = "control"),
                 data.frame(threshold = th$threshold, pct = th$interstitial_ipf_pct, condition = "IPF"))
p3C <- ggplot(th_long, aes(threshold, pct, colour = condition)) + geom_line(linewidth = 0.4) +
  geom_point(size = 1.2) +
  scale_colour_manual(values = condition_colours, labels = condition_labels, name = NULL) +
  scale_y_continuous(limits = c(0, NA)) + scale_x_continuous(labels = minus) +
  labs(x = "Minimum niche score", y = "Interstitial ECM spots (%)", title = "Niche threshold") +
  theme_fig + theme(legend.position = "top")

gt <- res("sensitivity_graph_tests")
gt$graph <- factor(c(ring1 = "120 µm", r240 = "240 µm", knn6 = "6 nearest")[gt$graph],
                   c("120 µm", "240 µm", "6 nearest"))
gt$category <- factor(nice_label(gt$feature), rev(nice_label(paste0(cats, "_adj"))))
p3D <- ggplot(gt, aes(difference, category, colour = graph, shape = p_value < 0.05, group = graph)) +
  geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey50") +
  geom_point(size = 1.6, position = position_dodge(width = 0.6)) +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), labels = c(`TRUE` = expression(Nominal~italic(P) < 0.05), `FALSE` = expression(Nominal~italic(P) >= 0.05)),
                     name = NULL) +
  scale_colour_manual(values = c("#22336B", "#6F8FC2", "#B8860B"), name = NULL) +
  labs(x = "\u0394 Moran's I", y = NULL, title = "Neighbor graph") + theme_fig +
  theme(legend.position = "right")

loo <- res("sensitivity_leave_one_lung_out")
loo$condition <- ifelse(startsWith(loo$omitted, "HC_"), "control", "IPF")
loo <- loo[order(loo$condition != "control", loo$omitted), ]
loo$omitted <- factor(lung_lab(loo$omitted), rev(lung_lab(loo$omitted)))
all_diff <- 100 * res("niche_fraction_tests")$difference[res("niche_fraction_tests")$feature == "interstitial"]
p3E <- ggplot(loo, aes(interstitial_diff_pp, omitted)) +
  geom_vline(xintercept = all_diff, linetype = "dashed", linewidth = 0.25, colour = "grey50") +
  geom_segment(aes(x = all_diff, xend = interstitial_diff_pp, yend = omitted), linewidth = 0.3, colour = "grey60") +
  geom_point(aes(fill = condition), size = 1.6, shape = 21, stroke = 0.3) +
  scale_fill_manual(values = condition_colours, guide = "none") +
  labs(x = "\u0394 interstitial ECM spots (pp)", y = "Lung omitted", title = "Leave one lung out") +
  theme_fig

fig3 <- (p3A | p3B | p3C) / (p3D | p3E) + plot_layout(heights = c(1, 1.2)) +
  plot_annotation(tag_levels = "A")
ggsave(file.path(fig_dir, "Sensitivity_analyses.pdf"), fig3, width = 6.5, height = 5, device = cairo_pdf)
ggsave(file.path(fig_dir, "Sensitivity_analyses.png"), fig3, width = 6.5, height = 5, dpi = 300)
cat("figures written\n")
