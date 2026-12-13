## ============================================================
##  step9_corrected_viper_and_composition_audit.R
##
##  Answers the two reviewer questions raised in the manuscript audit.
##
##  PART A  Does the master-regulator result survive composition
##          correction? Reruns msVIPER on the Wald statistics from the
##          composition-corrected DESeq2 model
##          (~ age + sex + neu_score + ast_score + group) and compares
##          every TF with the original (uncorrected) VIPER run.
##          Focus: REST, NR2F1, NF-kB, IFN/JAK-STAT, SPI1/CEBPA.
##
##  PART B  How solid is the 98% composition-driven partition?
##          Counts DEGs that were called "composition-driven" only
##          because padj was NA (Cook's outlier / independent
##          filtering), cell-intrinsic genes whose direction flipped,
##          genes that lost significance but kept most of their effect
##          (power loss, not explanation), SE inflation, collinearity
##          between the composition scores and group, and DEGs that are
##          themselves BRETIGEA marker genes (circularity).
##
##  Method matches step4 exactly: DoRothEA A/B/C, tx2gene symbol
##  mapping, one row per symbol (max |stat|), msviper minsize = 10,
##  likelihood = 1, BH correction across all TFs.
##
##  Reads only existing objects. Overwrites nothing from steps 1-8.
##  New outputs are prefixed "step9_".
##
##  Run from the repository root (after steps 1-5):
##    Rscript scripts/step9_corrected_viper_and_composition_audit.R
##  Runtime: about 2-5 minutes on the M3 Air.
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

needed  <- c("dds_corr_n45.rds", "res_raw_df_n45.rds",
             "res_corr_apeglm_n45.rds", "viper_df_n45.rds")
missing <- needed[!file.exists(file.path(OUT_RDS, needed))]
if (length(missing) > 0) {
  stop("Missing in ", OUT_RDS, ": ", paste(missing, collapse = ", "))
}
for (d in c(OUT_FIG, OUT_TBL)) if (!dir.exists(d)) dir.create(d, recursive = TRUE)


# ---- 1. LIBRARIES ----------------------------------------------
suppressPackageStartupMessages({
  library(DESeq2)
  library(viper)
  library(dorothea)
  library(BRETIGEA)
  library(ggplot2)
  library(ggrepel)
})


# ---- 2. LOGGING HELPERS (everything printed is also saved) -----
log_lines <- character(0)
say <- function(fmt, ...) {
  txt <- if (length(list(...)) > 0) sprintf(fmt, ...) else fmt
  cat(txt, "\n", sep = "")
  log_lines <<- c(log_lines, txt)
}
show_df <- function(df) {
  out <- capture.output(print(df, row.names = FALSE))
  cat(out, sep = "\n")
  log_lines <<- c(log_lines, out)
}
rule <- function(title) {
  say("")
  say(paste(rep("=", 66), collapse = ""))
  say(title)
  say(paste(rep("=", 66), collapse = ""))
}


# ---- 3. SHARED INPUTS ------------------------------------------
tx2gene   <- read.csv(TX2GENE_PATH, stringsAsFactors = FALSE)
if (!all(c("GENEID", "GENENAME") %in% names(tx2gene))) {
  # bundled data/tx2gene.csv uses biomaRt column names
  names(tx2gene)[names(tx2gene) == "ensembl_gene_id"]    <- "GENEID"
  names(tx2gene)[names(tx2gene) == "external_gene_name"] <- "GENENAME"
}
tx2gene_u <- unique(tx2gene[, c("GENEID", "GENENAME")])
tx2gene_u$GENEID_clean <- sub("\\.[0-9]+$", "", tx2gene_u$GENEID)
to_symbol <- function(ids) {
  tx2gene_u$GENENAME[match(sub("\\.[0-9]+$", "", ids), tx2gene_u$GENEID_clean)]
}

# Uncorrected Wald results (step 2, unshrunken)
uncorr_df <- readRDS(file.path(OUT_RDS, "res_raw_df_n45.rds"))

# Corrected Wald results: recomputed from the saved step 5 fit (no refitting)
dds_corr  <- readRDS(file.path(OUT_RDS, "dds_corr_n45.rds"))
coef_name <- grep("COVID.*Control", resultsNames(dds_corr), value = TRUE)
stopifnot(length(coef_name) == 1)
res_corr_raw <- results(dds_corr, name = coef_name, alpha = 0.05)
corr_df <- as.data.frame(res_corr_raw)
corr_df$gene_id     <- rownames(corr_df)
corr_df$gene_symbol <- to_symbol(corr_df$gene_id)
saveRDS(res_corr_raw, file.path(OUT_RDS, "step9_res_corr_raw_n45.rds"))

# Corrected apeglm LFCs (step 5)
corr_shr <- as.data.frame(readRDS(file.path(OUT_RDS, "res_corr_apeglm_n45.rds")))
corr_shr$gene_id <- rownames(corr_shr)

# One row per symbol, keeping the max |stat| row (same rule as step 4)
dedup_by_symbol <- function(df) {
  df <- df[!is.na(df$stat) & !is.na(df$gene_symbol) & nzchar(df$gene_symbol), ]
  df <- df[order(-abs(df$stat)), ]
  df <- df[!duplicated(df$gene_symbol), ]
  rownames(df) <- df$gene_symbol
  df
}
uncorr_sym <- dedup_by_symbol(uncorr_df)
corr_sym   <- dedup_by_symbol(corr_df)
sig_uncorr <- setNames(uncorr_sym$stat, uncorr_sym$gene_symbol)
sig_corr   <- setNames(corr_sym$stat,   corr_sym$gene_symbol)

# DoRothEA A/B/C regulon (same as step 4)
data("dorothea_hs", package = "dorothea")
reg_abc <- dorothea_hs[dorothea_hs$confidence %in% c("A", "B", "C"), ]
regulon_viper <- lapply(split(reg_abc, reg_abc$tf), function(r) {
  tfmode <- setNames(r$mor, r$target)
  list(tfmode = tfmode, likelihood = rep(1, length(tfmode)))
})

run_msviper <- function(sig) {
  set.seed(42)
  msv <- msviper(ges = sig, regulon = regulon_viper, minsize = 10, verbose = FALSE)
  df <- data.frame(TF     = names(msv$es$nes),
                   NES    = as.numeric(msv$es$nes),
                   pvalue = as.numeric(msv$es$p.value),
                   size   = as.numeric(msv$es$size[names(msv$es$nes)]),
                   stringsAsFactors = FALSE)
  df$padj <- p.adjust(df$pvalue, method = "BH")
  df
}

# BRETIGEA top-50 markers per cell type (what brainCells(nMarker = 50) used)
marker_cell <- character(0)
mk_env <- new.env()
mk_ok <- tryCatch({
  data("markers_df_human_brain", package = "BRETIGEA", envir = mk_env)
  exists("markers_df_human_brain", envir = mk_env)
}, warning = function(w) FALSE, error = function(e) FALSE)
if (mk_ok) {
  mk <- get("markers_df_human_brain", envir = mk_env)
  mk_top <- do.call(rbind, lapply(split(mk, mk$cell), function(d) head(d, 50)))
  marker_cell <- setNames(as.character(mk_top$cell), as.character(mk_top$markers))
} else {
  warning("BRETIGEA marker table not found; marker-overlap checks will be skipped.")
}
cell_names <- c(ast = "astrocyte", end = "endothelial", mic = "microglia",
                neu = "neuron", oli = "oligodendrocyte", opc = "OPC")


## ============================================================
## PART A - VIPER ON COMPOSITION-CORRECTED STATISTICS
## ============================================================

rule("PART A1 - Reproducibility check (uncorrected VIPER rerun)")
vip_u   <- run_msviper(sig_uncorr)
saved   <- readRDS(file.path(OUT_RDS, "viper_df_n45.rds"))
chk     <- merge(saved[, c("TF", "NES")], vip_u[, c("TF", "NES")],
                 by = "TF", suffixes = c("_saved", "_rerun"))
max_dif <- max(abs(chk$NES_saved - chk$NES_rerun))
say("Signature size: %d unique symbols", length(sig_uncorr))
say("TFs tested: %d | significant (padj < 0.05): %d (saved run: %d)",
    nrow(vip_u), sum(vip_u$padj < 0.05), sum(saved$padj < 0.05))
say("Max |NES difference| vs saved step 4 run: %.4f", max_dif)
if (max_dif > 0.01) {
  say("WARNING: rerun does not match the saved step 4 results.")
  say("Stop and paste this output before interpreting Part A2.")
} else {
  say("OK: rerun reproduces step 4. Part A2 is a like-for-like comparison.")
}

rule("PART A2 - VIPER on composition-corrected Wald statistics")
vip_c <- run_msviper(sig_corr)
say("Corrected signature size: %d unique symbols", length(sig_corr))
say("TFs tested: %d | significant (padj < 0.05): %d (%d activated, %d suppressed)",
    nrow(vip_c), sum(vip_c$padj < 0.05),
    sum(vip_c$padj < 0.05 & vip_c$NES > 0), sum(vip_c$padj < 0.05 & vip_c$NES < 0))
saveRDS(vip_c, file.path(OUT_RDS, "step9_viper_df_corrected_n45.rds"))

cmp <- merge(vip_u[, c("TF", "NES", "padj", "size")],
             vip_c[, c("TF", "NES", "padj", "size")],
             by = "TF", all = TRUE, suffixes = c("_uncorr", "_corr"))
sigU <- !is.na(cmp$padj_uncorr) & cmp$padj_uncorr < 0.05
sigC <- !is.na(cmp$padj_corr)   & cmp$padj_corr   < 0.05
same <- sign(cmp$NES_uncorr) == sign(cmp$NES_corr)
cmp$status <- ifelse(is.na(cmp$NES_uncorr) | is.na(cmp$NES_corr), "Tested in one model only",
              ifelse(sigU & sigC &  same, "Retained",
              ifelse(sigU & sigC & !same, "Flipped direction",
              ifelse(sigU & !sigC,        "Lost after correction",
              ifelse(!sigU & sigC,        "Emerged after correction", "NS in both")))))
cmp <- cmp[order(-abs(cmp$NES_uncorr)), ]

st <- table(cmp$status)
for (s in names(st)) say("  %-26s %d", s, st[[s]])
ok <- complete.cases(cmp$NES_uncorr, cmp$NES_corr)
say("Spearman correlation of NES (uncorrected vs corrected): %.3f",
    cor(cmp$NES_uncorr[ok], cmp$NES_corr[ok], method = "spearman"))

# Marker overlap of each TF's tested regulon (circularity indicator)
overlap_frac <- function(tf, cell = NULL) {
  tg <- intersect(names(regulon_viper[[tf]]$tfmode), names(sig_uncorr))
  if (length(tg) == 0 || length(marker_cell) == 0) return(NA_real_)
  mc <- marker_cell[tg]
  if (is.null(cell)) mean(!is.na(mc)) else mean(!is.na(mc) & mc == cell)
}
cmp$pct_targets_BRETIGEA_marker <- round(100 * sapply(cmp$TF, overlap_frac), 1)
cmp$pct_targets_neuron_marker   <- round(100 * sapply(cmp$TF, overlap_frac, cell = "neu"), 1)

write.csv(cmp, file.path(OUT_TBL, "step9_VIPER_uncorrected_vs_corrected.csv"), row.names = FALSE)

headline <- c("RELA", "NFKB1", "RELB", "IRF2", "STAT3", "STAT2", "STAT1",
              "SPI1", "CEBPA", "SP1", "REST", "TP53", "FOXO3", "NFE2L2",
              "HMBOX1", "NR2F1")
hl <- cmp[match(headline, cmp$TF), c("TF", "NES_uncorr", "padj_uncorr",
                                     "NES_corr", "padj_corr", "status",
                                     "pct_targets_neuron_marker")]
hl$NES_uncorr  <- round(hl$NES_uncorr, 2)
hl$NES_corr    <- round(hl$NES_corr, 2)
hl$padj_uncorr <- signif(hl$padj_uncorr, 2)
hl$padj_corr   <- signif(hl$padj_corr, 2)
say("")
say("Headline TFs (manuscript Table 2 + Figure 7):")
show_df(hl)


rule("PART A3 - REST and NR2F1 regulon targets, before vs after correction")
target_table <- function(tf) {
  tfm <- regulon_viper[[tf]]$tfmode
  tg  <- intersect(names(tfm), names(sig_uncorr))
  data.frame(
    TF            = tf,
    target        = tg,
    mode          = ifelse(tfm[tg] > 0, "activated", "repressed"),
    stat_uncorr   = round(uncorr_sym[tg, "stat"], 2),
    padj_uncorr   = signif(uncorr_sym[tg, "padj"], 2),
    stat_corr     = round(corr_sym[tg, "stat"], 2),
    padj_corr     = signif(corr_sym[tg, "padj"], 2),
    BRETIGEA_cell = ifelse(is.na(marker_cell[tg]), "",
                           cell_names[marker_cell[tg]]),
    stringsAsFactors = FALSE
  )
}
rest_tbl  <- target_table("REST")
nr2f1_tbl <- target_table("NR2F1")
write.csv(rbind(rest_tbl, nr2f1_tbl),
          file.path(OUT_TBL, "step9_REST_NR2F1_targets_before_after.csv"), row.names = FALSE)
say("REST targets in the signature: %d (full table also saved for NR2F1)", nrow(rest_tbl))
show_df(rest_tbl[order(rest_tbl$stat_uncorr), ])


# ---- Figure: NES before vs after correction --------------------
plot_df <- cmp[complete.cases(cmp$NES_uncorr, cmp$NES_corr), ]
plot_df$label <- ifelse(plot_df$TF %in% headline, plot_df$TF, "")
p_nes <- ggplot(plot_df, aes(NES_uncorr, NES_corr, color = status)) +
  geom_hline(yintercept = 0, color = "grey80") +
  geom_vline(xintercept = 0, color = "grey80") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50") +
  geom_point(size = 2, alpha = 0.8) +
  geom_text_repel(aes(label = label), size = 3, color = "black",
                  max.overlaps = 40, min.segment.length = 0) +
  scale_color_manual(values = c("Retained" = "#C0392B",
                                "Lost after correction" = "#2E86C1",
                                "Emerged after correction" = "#27AE60",
                                "Flipped direction" = "#8E44AD",
                                "NS in both" = "grey75",
                                "Tested in one model only" = "black"),
                     name = NULL) +
  labs(x = "NES, uncorrected model (~ age + sex + group)",
       y = "NES, composition-corrected model (+ neu_score + ast_score)",
       title = "TF activity before vs after composition correction",
       subtitle = sprintf("msVIPER, DoRothEA A/B/C | %d TFs significant before, %d after (n = 45)",
                          sum(sigU), sum(sigC))) +
  theme_bw(base_size = 11)
ggsave(file.path(OUT_FIG, "step9_VIPER_NES_uncorrected_vs_corrected.png"),
       p_nes, width = 9, height = 6.5, dpi = 300, bg = "white")


## ============================================================
## PART B - AUDIT OF THE COMPOSITION PARTITION
## ============================================================

rule("PART B1 - Rebuild the partition from the raw objects")
m <- merge(uncorr_df[, c("gene_id", "gene_symbol", "baseMean", "log2FoldChange",
                         "lfcSE", "pvalue", "padj")],
           corr_df[, c("gene_id", "log2FoldChange", "lfcSE", "pvalue", "padj")],
           by = "gene_id", suffixes = c("_u", "_c"))
m$LFC_c_apeglm <- corr_shr$log2FoldChange[match(m$gene_id, corr_shr$gene_id)]

sig_u <- !is.na(m$padj_u) & m$padj_u < 0.05
sig_c <- !is.na(m$padj_c) & m$padj_c < 0.05
degs  <- m[sig_u, ]
n_deg <- nrow(degs)

degs$corr_outcome <- ifelse(is.na(degs$pvalue_c), "padj NA (Cook's outlier)",
                     ifelse(is.na(degs$padj_c),   "padj NA (independent filtering)",
                     ifelse(degs$padj_c < 0.05,   "Significant", "Not significant")))
degs$same_sign <- sign(degs$log2FoldChange_u) == sign(degs$log2FoldChange_c)
degs$status_detail <- with(degs, ifelse(
  corr_outcome == "Significant" &  same_sign, "Cell-intrinsic, same direction",
  ifelse(corr_outcome == "Significant" & !same_sign, "Cell-intrinsic, direction FLIPPED",
  ifelse(corr_outcome == "Not significant", "Lost: not significant",
         paste0("Lost: ", corr_outcome)))))

n_intr <- sum(degs$corr_outcome == "Significant")
say("DEGs, uncorrected model:            %d   (manuscript: 7,079)", n_deg)
say("Significant in corrected model:     %d   (all genes)", sum(sig_c))
say("Emerged only after correction:      %d", sum(!sig_u & sig_c))
say("Cell-intrinsic as defined in step 5: %d (%.1f%%)   (console: 114)",
    n_intr, 100 * n_intr / n_deg)
say("")
say("Breakdown of the %d uncorrected DEGs:", n_deg)
bd <- table(degs$status_detail)
for (s in names(bd)) say("  %-40s %5d  (%4.1f%%)", s, bd[[s]], 100 * bd[[s]] / n_deg)

n_na    <- sum(grepl("padj NA", degs$corr_outcome))
n_conc  <- sum(degs$status_detail == "Cell-intrinsic, same direction")
n_test  <- n_deg - n_na
say("")
say("Stricter partition (drop corrected-padj NA; require same direction):")
say("  Testable DEGs:                %d", n_test)
say("  Cell-intrinsic, concordant:   %d (%.1f%%)", n_conc, 100 * n_conc / n_test)
say("  Composition-driven:           %d (%.1f%%)", n_test - n_conc, 100 * (n_test - n_conc) / n_test)


rule("PART B2 - Lost significance vs lost effect (like-for-like raw LFCs)")
lost <- degs[degs$status_detail != "Cell-intrinsic, same direction" &
             degs$status_detail != "Cell-intrinsic, direction FLIPPED", ]
lost$ratio <- lost$log2FoldChange_c / lost$log2FoldChange_u
lost$effect_class <- ifelse(lost$ratio >= 0.5, "Effect kept >= 50% (significance lost)",
                     ifelse(lost$ratio > 0,   "Effect attenuated (0-50%)",
                                              "Effect collapsed or reversed"))
ec <- table(lost$effect_class)
say("Among %d 'composition-driven' DEGs (raw corrected LFC / raw uncorrected LFC):", nrow(lost))
for (s in names(ec)) say("  %-40s %5d  (%4.1f%%)", s, ec[[s]], 100 * ec[[s]] / nrow(lost))
say("Median LFC ratio (corrected / uncorrected): %.2f", median(lost$ratio, na.rm = TRUE))
se_ratio <- degs$lfcSE_c / degs$lfcSE_u
say("Median lfcSE inflation across all DEGs (corrected / uncorrected): %.2fx",
    median(se_ratio, na.rm = TRUE))
say("Note: the step 5 scatter compared RAW uncorrected LFCs with apeglm-SHRUNKEN")
say("corrected LFCs. Wider corrected SEs mean stronger shrinkage, which exaggerates")
say("the visual collapse. The ratios above use raw LFCs on both axes.")


rule("PART B3 - Collinearity between composition scores and group")
cd <- as.data.frame(colData(dds_corr))
covid <- as.numeric(grepl("COVID", cd$group))
r2  <- summary(lm(covid ~ age + sex + neu_score + ast_score, data = cd))$r.squared
say("Correlation with COVID status:  neu_score r = %.2f | ast_score r = %.2f",
    cor(covid, cd$neu_score), cor(covid, cd$ast_score))
say("Correlation neu_score vs ast_score: r = %.2f", cor(cd$neu_score, cd$ast_score))
say("R-squared of group on the other covariates: %.2f -> VIF for group = %.2f",
    r2, 1 / (1 - r2))


rule("PART B4 - Circularity: DEGs that are BRETIGEA marker genes")
if (length(marker_cell) > 0) {
  degs$BRETIGEA_cell <- ifelse(is.na(marker_cell[degs$gene_symbol]), "",
                               cell_names[marker_cell[degs$gene_symbol]])
  mk_degs <- degs[degs$BRETIGEA_cell != "", ]
  say("BRETIGEA markers among the %d DEGs: %d", n_deg, nrow(mk_degs))
  tab <- as.data.frame.matrix(table(mk_degs$BRETIGEA_cell, mk_degs$status_detail))
  show_df(cbind(marker_cell_type = rownames(tab), tab))
} else {
  degs$BRETIGEA_cell <- ""
  say("Skipped (marker table unavailable).")
}


rule("PART B5 - Reconcile 7,079 (Ensembl) vs 6,603 (symbol) denominators")
say("DEGs with a tx2gene symbol:           %d", sum(!is.na(degs$gene_symbol) & nzchar(degs$gene_symbol)))
say("Unique tx2gene symbols among DEGs:    %d", length(unique(na.omit(degs$gene_symbol))))
if (requireNamespace("org.Hs.eg.db", quietly = TRUE) &&
    requireNamespace("AnnotationDbi", quietly = TRUE)) {
  org_sym <- suppressMessages(AnnotationDbi::mapIds(
    org.Hs.eg.db::org.Hs.eg.db, keys = sub("\\..*$", "", degs$gene_id),
    column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first"))
  say("DEGs with an org.Hs.eg.db symbol:     %d   (step 7b basis for 6,603)",
      length(unique(na.omit(org_sym))))
}


rule("PART B6 - Genes named in the manuscript")
key_genes <- c("MT2A", "MT1E", "BCL2A1", "CXCL10", "STAT1", "SOCS3", "MMP9",
               "BDNF", "GRIN3A", "KIF21B", "LINGO1", "CPNE7")
kg <- degs[degs$gene_symbol %in% key_genes,
           c("gene_symbol", "baseMean", "log2FoldChange_u", "log2FoldChange_c",
             "LFC_c_apeglm", "padj_u", "padj_c", "status_detail")]
kg$baseMean         <- round(kg$baseMean, 1)
kg$log2FoldChange_u <- round(kg$log2FoldChange_u, 2)
kg$log2FoldChange_c <- round(kg$log2FoldChange_c, 2)
kg$LFC_c_apeglm     <- round(kg$LFC_c_apeglm, 2)
kg$padj_u           <- signif(kg$padj_u, 2)
kg$padj_c           <- signif(kg$padj_c, 2)
show_df(kg[order(kg$status_detail, kg$gene_symbol), ])

write.csv(degs, file.path(OUT_TBL, "step9_composition_audit_all_DEGs.csv"), row.names = FALSE)


## ============================================================
## VERDICT
## ============================================================
rule("VERDICT FOR THE MANUSCRIPT")
rest_status <- cmp$status[cmp$TF == "REST"]
if (length(rest_status) == 0) rest_status <- "not tested"
say("REST after correction: %s", rest_status)
if (rest_status == "Retained") {
  say("  -> REST survives composition correction. Keep the REST section and")
  say("     add one sentence reporting the corrected NES and padj.")
} else {
  say("  -> REST does not survive. Its uncorrected signal is explained by the")
  say("     neuronal-gene loss. Reframe REST as a composition readout or move it")
  say("     to a supplementary sensitivity result; remove it from the title/abstract.")
}
for (tf in c("RELA", "NFKB1", "STAT1", "NR2F1", "HMBOX1", "SPI1")) {
  s <- cmp$status[cmp$TF == tf]
  say("  %-7s %s", tf, if (length(s)) s else "not tested")
}

writeLines(log_lines, file.path(OUT_TBL, "step9_summary.txt"))
say("")
say("Saved:")
say("  %s", file.path(OUT_TBL, "step9_summary.txt"))
say("  %s", file.path(OUT_TBL, "step9_VIPER_uncorrected_vs_corrected.csv"))
say("  %s", file.path(OUT_TBL, "step9_REST_NR2F1_targets_before_after.csv"))
say("  %s", file.path(OUT_TBL, "step9_composition_audit_all_DEGs.csv"))
say("  %s", file.path(OUT_FIG, "step9_VIPER_NES_uncorrected_vs_corrected.png"))
