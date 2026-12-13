## ============================================================
##  step9b_figures_after_correction.R
##
##  Builds the three manuscript figures that replace or extend the
##  composition-correction results, from the step 9 output tables:
##
##    Figure10_LFC_raw_uncorr_vs_corr_n45.png
##        Unshrunken LFC (uncorrected model) vs unshrunken LFC
##        (composition-corrected model) for all 7,079 DEGs, colored
##        by the stricter partition (same-direction cell-intrinsic,
##        reversed direction, composition-driven, not testable).
##        Replaces the old Figure 10, which plotted raw uncorrected
##        LFCs against apeglm-shrunken corrected LFCs.
##
##    Figure11_composition_partition_n45.png
##        Counts for the four partition categories.
##
##    Figure12_VIPER_before_after_n45.png
##        Dumbbell plot of NES before vs after composition correction
##        for the headline transcription factors.
##
##  Also prints the full lists of TFs retained and emerged after
##  correction (paste this console output back to Claude).
##
##  Needs: step9 already run. Reads CSVs only; no model refitting.
##
##  Run from the repository root (after step 9):
##    Rscript scripts/step9b_figures_after_correction.R
##  Runtime: under 30 seconds.
## ============================================================


# ---- 0. PATHS (loaded from config.R at repo root) -------------
if (file.exists("config.R")) {
  source("config.R")
} else if (file.exists("../config.R")) {
  source("../config.R")
} else {
  stop("Cannot find config.R. Set your working directory to the ",
       "repository root before running this script.")
}

f_degs <- file.path(OUT_TBL, "step9_composition_audit_all_DEGs.csv")
f_vip  <- file.path(OUT_TBL, "step9_VIPER_uncorrected_vs_corrected.csv")
for (f in c(f_degs, f_vip)) {
  if (!file.exists(f)) stop("Not found: ", f, "\nRun step9 first.")
}


# ---- 1. LIBRARIES ----------------------------------------------
suppressPackageStartupMessages({
  library(ggplot2)
  library(ggrepel)
})

theme_ms <- theme_bw(base_size = 13) +
  theme(plot.title    = element_text(face = "bold", size = 15),
        plot.subtitle = element_text(color = "grey30", size = 11),
        panel.grid.minor = element_blank(),
        legend.title  = element_blank())


# ---- 2. FIGURE 10: raw LFC before vs after ---------------------
degs <- read.csv(f_degs, stringsAsFactors = FALSE)

cat_map <- c("Cell-intrinsic, same direction"        = "Cell-intrinsic",
             "Cell-intrinsic, direction FLIPPED"     = "Reversed direction",
             "Lost: not significant"                 = "Composition-driven",
             "Lost: padj NA (independent filtering)" = "Not testable after correction",
             "Lost: padj NA (Cook's outlier)"        = "Not testable after correction")
degs$category <- cat_map[degs$status_detail]
stopifnot(!any(is.na(degs$category)))

lev <- c("Composition-driven", "Not testable after correction",
         "Reversed direction", "Cell-intrinsic")
n_cat <- table(factor(degs$category, levels = lev))
lab   <- sprintf("%s (n = %s)", lev, format(as.integer(n_cat), big.mark = ",", trim = TRUE))
names(lab) <- lev
degs$category <- factor(degs$category, levels = lev)
degs <- degs[order(degs$category), ]          # draw intrinsic genes last (on top)

key_genes <- c("MT2A", "MT1E", "GRIN3A", "KIF21B", "SOCS3", "MMP9",
               "CXCL10", "BCL2A1", "BDNF", "STAT1", "LINGO1")
degs$label <- ifelse(degs$gene_symbol %in% key_genes, degs$gene_symbol, "")

# Plot range: central 99.6% of values, widened to include every labelled gene
rng <- function(v, keep) {
  q <- quantile(v, c(0.002, 0.998), na.rm = TRUE)
  r <- range(c(q, keep), na.rm = TRUE)
  r + c(-0.3, 0.3)
}
xl <- rng(degs$log2FoldChange_u, degs$log2FoldChange_u[degs$label != ""])
yl <- rng(degs$log2FoldChange_c, degs$log2FoldChange_c[degs$label != ""])
n_out <- sum(degs$log2FoldChange_u < xl[1] | degs$log2FoldChange_u > xl[2] |
             degs$log2FoldChange_c < yl[1] | degs$log2FoldChange_c > yl[2], na.rm = TRUE)

p10 <- ggplot(degs, aes(log2FoldChange_u, log2FoldChange_c, color = category)) +
  geom_hline(yintercept = 0, color = "grey75") +
  geom_vline(xintercept = 0, color = "grey75") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey40") +
  geom_point(size = 1, alpha = 0.6) +
  geom_text_repel(data = degs[degs$label != "", ], aes(label = label),
                  color = "black", size = 3.6, max.overlaps = 50,
                  min.segment.length = 0, box.padding = 0.5, seed = 42) +
  scale_color_manual(values = c("Composition-driven"            = "#B8C4CE",
                                "Not testable after correction" = "#E59866",
                                "Reversed direction"            = "#8E44AD",
                                "Cell-intrinsic"                = "#C0392B"),
                     labels = lab) +
  guides(color = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  coord_cartesian(xlim = xl, ylim = yl) +
  labs(x = "Log2 fold change, uncorrected model (unshrunken)",
       y = "Log2 fold change, corrected model (unshrunken)",
       title = "DEG effect sizes before and after composition correction",
       subtitle = sprintf("7,079 DEGs (n = 45); dashed line y = x; %d points beyond the plotted range",
                          n_out)) +
  theme_ms + theme(legend.position = "right")

ggsave(file.path(OUT_FIG, "Figure10_LFC_raw_uncorr_vs_corr_n45.png"),
       p10, width = 10, height = 6.5, dpi = 300, bg = "white")


# ---- 3. FIGURE 11: partition counts ----------------------------
part <- data.frame(category = factor(lev, levels = rev(c("Cell-intrinsic", "Reversed direction",
                                                         "Composition-driven",
                                                         "Not testable after correction"))),
                   n = as.integer(n_cat[lev]))
n_test <- sum(part$n) - part$n[part$category == "Not testable after correction"]
part$label <- sprintf("%s  (%.1f%% of all DEGs)", format(part$n, big.mark = ",", trim = TRUE),
                      100 * part$n / sum(part$n))

p11 <- ggplot(part, aes(x = n, y = category, fill = category)) +
  geom_col(width = 0.65) +
  geom_text(aes(label = label), hjust = -0.05, size = 4.2) +
  scale_fill_manual(values = c("Composition-driven"            = "#5D6D7E",
                               "Not testable after correction" = "#E59866",
                               "Reversed direction"            = "#8E44AD",
                               "Cell-intrinsic"                = "#C0392B"),
                    guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.45))) +
  labs(x = "Number of DEGs", y = NULL,
       title = "Partition of the 7,079 DEGs after composition correction",
       subtitle = sprintf("Of %s testable DEGs: %.1f%% cell-intrinsic, %.1f%% composition-driven",
                          format(n_test, big.mark = ","),
                          100 * n_cat[["Cell-intrinsic"]] / n_test,
                          100 * (n_test - n_cat[["Cell-intrinsic"]]) / n_test)) +
  theme_ms + theme(panel.grid.major.y = element_blank())

ggsave(file.path(OUT_FIG, "Figure11_composition_partition_n45.png"),
       p11, width = 10, height = 4.5, dpi = 300, bg = "white")


# ---- 4. FIGURE 12: VIPER NES before vs after -------------------
cmp <- read.csv(f_vip, stringsAsFactors = FALSE)
headline <- c("RELA", "NFKB1", "RELB", "IRF2", "STAT3", "STAT2", "STAT1",
              "SPI1", "CEBPA", "SP1", "REST", "TP53", "FOXO3", "NFE2L2",
              "HMBOX1", "NR2F1")
hl <- cmp[cmp$TF %in% headline, ]
hl$TF <- factor(hl$TF, levels = hl$TF[order(hl$NES_corr)])
hl$status <- factor(hl$status, levels = c("Retained", "Lost after correction",
                                          "Emerged after correction", "NS in both",
                                          "Flipped direction"))

p12 <- ggplot(hl, aes(y = TF)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_segment(aes(x = NES_uncorr, xend = NES_corr, yend = TF), color = "grey60",
               linewidth = 0.8) +
  geom_point(aes(x = NES_uncorr), shape = 21, fill = "white", color = "grey35",
             size = 3, stroke = 0.9) +
  geom_point(aes(x = NES_corr, color = status), size = 3.4) +
  scale_color_manual(values = c("Retained"                 = "#C0392B",
                                "Lost after correction"    = "#2E86C1",
                                "Emerged after correction" = "#27AE60",
                                "NS in both"               = "grey55",
                                "Flipped direction"        = "#8E44AD"),
                     drop = TRUE) +
  labs(x = "Normalized enrichment score (NES)", y = NULL,
       title = "Transcription factor activity before and after composition correction",
       subtitle = "Open circle: uncorrected model. Filled circle: corrected model, colored by status.") +
  theme_ms + theme(legend.position = "right")

ggsave(file.path(OUT_FIG, "Figure12_VIPER_before_after_n45.png"),
       p12, width = 10, height = 6.5, dpi = 300, bg = "white")


# ---- 5. CONSOLE OUTPUT TO PASTE BACK ---------------------------
fmt <- function(d) {
  d <- d[, c("TF", "NES_uncorr", "padj_uncorr", "NES_corr", "padj_corr")]
  d$NES_uncorr  <- round(d$NES_uncorr, 2);  d$NES_corr  <- round(d$NES_corr, 2)
  d$padj_uncorr <- signif(d$padj_uncorr, 2); d$padj_corr <- signif(d$padj_corr, 2)
  d
}
cat("\n=== TFs RETAINED after correction (significant in both, same sign) ===\n")
print(fmt(cmp[cmp$status == "Retained", ]), row.names = FALSE)
cat("\n=== TFs EMERGED after correction (significant only after) ===\n")
em <- cmp[cmp$status == "Emerged after correction", ]
print(fmt(em[order(em$padj_corr), ]), row.names = FALSE)
cat(sprintf("\nFigure 10: %d points fall outside the plotted range.\n", n_out))
cat("\nSaved:\n")
cat("  ", file.path(OUT_FIG, "Figure10_LFC_raw_uncorr_vs_corr_n45.png"), "\n")
cat("  ", file.path(OUT_FIG, "Figure11_composition_partition_n45.png"), "\n")
cat("  ", file.path(OUT_FIG, "Figure12_VIPER_before_after_n45.png"), "\n")
