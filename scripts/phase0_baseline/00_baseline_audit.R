# ================================================================
# Phase 0, script 00 - Baseline audit of this computer (read-only)
# Project: COVID-19 frontal cortex, GSE188847
# Save as: scripts/phase0_baseline/00_baseline_audit.R
# ----------------------------------------------------------------
# WHY
#   Manuscript v5 was not produced by the tx2gene.csv now in the public
#   repository. This script finds the original outputs and the original
#   mapping file on this computer, and compares them with v5.
#
# WHAT IT DOES
#   1. Records the machine, R version and package versions.
#   2. Records the state of the Git repository.
#   3. Looks for saved v5 outputs and every tx2gene file in the folders
#      listed under SEARCH_DIRS.
#   4. Compares saved results with the numbers printed in v5.
#   5. Copies the 92-gene list into a new local folder as a safety copy.
#
#   It reruns no analysis, installs nothing, sends nothing over the
#   internet, and never edits or deletes an existing file.
#
# OUTPUT  outputs/phase0_audit_<date-time>/   (ignored by Git)
# RUN     In RStudio, set the working directory to the repository root:
#         source("scripts/phase0_baseline/00_baseline_audit.R")
# NEEDS   Base R only. Usually under five minutes.
# ================================================================


# ---- 1. SETTINGS -----------------------------------------------
# Folders to search. Add the folder that holds your v5 work if it is
# somewhere else, for example "/Volumes/MyDrive/COVID".
SEARCH_DIRS <- c("~/Documents", "~/Desktop", "~/Downloads", ".")


# ---- 2. Safety and output folder -------------------------------
if (!file.exists("config.R") || !dir.exists("scripts")) {
  stop("Set the working directory to the repository root first ",
       "(Session > Set Working Directory > Choose Directory).")
}
out <- file.path("outputs", paste0("phase0_audit_", format(Sys.time(), "%Y%m%d_%H%M%S")))
dir.create(out, recursive = TRUE)

log_file <- file.path(out, "phase0_audit_report.txt")
say <- function(...) {
  x <- paste0(...)
  cat(x, "\n", sep = "")
  cat(x, "\n", sep = "", file = log_file, append = TRUE)
}
sh <- function(cmd, args) {
  r <- tryCatch(suppressWarnings(system2(cmd, args, stdout = TRUE, stderr = FALSE)),
                error = function(e) character(0))
  if (length(r) == 0) "not available" else r
}


# ---- 3. Machine and software -----------------------------------
say("=== 1. COMPUTER ===")
if (Sys.info()[["sysname"]] == "Darwin") {
  say("macOS:      ", sh("sw_vers", "-productVersion")[1])
  say("Processor:  ", sh("sysctl", c("-n", "machdep.cpu.brand_string"))[1])
  ram <- suppressWarnings(as.numeric(sh("sysctl", c("-n", "hw.memsize"))[1]))
  say("Memory:     ", if (is.na(ram)) "unknown" else paste(round(ram / 1024^3), "GB"))
} else {
  say("System:     ", Sys.info()[["sysname"]], " ", Sys.info()[["machine"]])
}
say("Free disk:  ", strsplit(tail(sh("df", c("-h", ".")), 1), " +")[[1]][4])
say("R:          ", R.version.string, " (", R.version$platform, ")")
pk <- c("tximport", "DESeq2", "apeglm", "viper", "dorothea", "BRETIGEA",
        "clusterProfiler", "org.Hs.eg.db", "edgeR", "limma", "Matrix")
ip <- installed.packages()[, "Version"]
for (p in pk) say(sprintf("  %-16s %s", p, if (p %in% names(ip)) ip[[p]] else "NOT INSTALLED"))


# ---- 4. Git state ----------------------------------------------
say("\n=== 2. GIT ===")
say("Branch:     ", sh("git", c("rev-parse", "--abbrev-ref", "HEAD"))[1])
say("Commit:     ", sh("git", c("rev-parse", "HEAD"))[1])
st <- sh("git", c("status", "--short"))
say("Uncommitted or untracked entries:")
for (s in if (identical(st, "not available")) "  none" else paste0("  ", st)) say(s)


# ---- 5. Search -------------------------------------------------
say("\n=== 3. FILES FOUND ===")
dirs <- unique(normalizePath(path.expand(SEARCH_DIRS[dir.exists(path.expand(SEARCH_DIRS))])))
find_files <- function(pattern) {
  hits <- unlist(lapply(dirs, function(d) {
    h <- sh("find", c(shQuote(d), "-type", "f", "-iname", shQuote(pattern)))
    if (identical(h, "not available")) character(0) else h
  }))
  sort(unique(normalizePath(hits[file.exists(hits)])))
}
home  <- normalizePath("~")
short <- function(p) sub(home, "~", p, fixed = TRUE)


# ---- 6. Every transcript-to-gene table -------------------------
tx <- find_files("*tx2gene*")
tx <- tx[grepl("\\.(csv|tsv|txt|rds)$", tx, ignore.case = TRUE)]
say("tx2gene files: ", length(tx))
bundled <- unname(tools::md5sum(file.path("data", "tx2gene.csv")))
for (f in tx) {
  n <- tryCatch({
    if (grepl("rds$", f, ignore.case = TRUE)) nrow(readRDS(f)) else length(count.fields(f, sep = "\n", quote = "")) - 1
  }, error = function(e) NA)
  m <- unname(tools::md5sum(f))
  say(sprintf("  %s\n     rows %s | %.1f MB | modified %s | md5 %s%s",
              short(f), format(n, big.mark = ","), file.size(f) / 1e6,
              format(file.mtime(f), "%Y-%m-%d"), m,
              if (identical(m, bundled)) " | same as the repository copy" else "  <-- DIFFERENT"))
}


# ---- 7. Compare saved outputs with manuscript v5 -----------------
say("\n=== 4. SAVED RESULTS COMPARED WITH MANUSCRIPT V5 ===")
audits <- find_files("step9_composition_audit_all_DEGs.csv")
say("Result folders found: ", length(audits))

row_out <- function(label, expected, found) {
  ok <- !is.na(found) && isTRUE(all.equal(as.numeric(expected), as.numeric(found)))
  say(sprintf("  %-46s v5 %-8s here %-8s %s", label, expected,
              if (is.na(found)) "missing" else format(found),
              if (is.na(found)) "?" else if (ok) "MATCH" else "DIFFERENT"))
  ok
}
get_csv <- function(dir, file) {
  p <- file.path(dir, file)
  if (file.exists(p)) read.csv(p, stringsAsFactors = FALSE) else NULL
}

k <- 0
for (f in audits) {
  k <- k + 1
  d <- dirname(f)
  say("\nFolder ", k, ": ", short(d))
  say("  saved ", format(file.mtime(f), "%Y-%m-%d %H:%M"))
  aud <- get_csv(d, basename(f))
  de  <- get_csv(d, "DEG_results_n45_raw_Wald.csv")
  vip <- get_csv(d, "step9_VIPER_uncorrected_vs_corrected.csv")
  lib <- get_csv(d, "library_sizes_n54.csv")

  sig <- if (is.null(de)) NULL else !is.na(de$padj) & de$padj < 0.05
  n_status <- function(p) sum(grepl(p, aud$status_detail, fixed = TRUE))
  nes <- function(tf, col) {
    if (is.null(vip) || !tf %in% vip$TF) NA else round(vip[[col]][match(tf, vip$TF)], 2)
  }
  ok <- c(
    row_out("Genes kept after filtering", 19973, if (is.null(de)) NA else nrow(de)),
    row_out("Largest library, million reads", 90.8, if (is.null(lib)) NA else round(max(lib$lib_size_M), 1)),
    row_out("Differentially expressed genes", 7079, if (is.null(de)) NA else sum(sig)),
    row_out("  higher in COVID-19", 4086, if (is.null(de)) NA else sum(sig & de$log2FoldChange > 0)),
    row_out("  lower in COVID-19", 2993, if (is.null(de)) NA else sum(sig & de$log2FoldChange < 0)),
    row_out("Significant in both, same direction", 92, n_status("same direction")),
    row_out("Significant in both, reversed", 20, n_status("FLIPPED")),
    row_out("No longer significant", 6170, n_status("Lost: not significant")),
    row_out("Not testable after adjustment", 797, n_status("padj NA")),
    row_out("Factors significant before", 31, if (is.null(vip)) NA else sum(vip$padj_uncorr < 0.05, na.rm = TRUE)),
    row_out("Factors significant after", 38, if (is.null(vip)) NA else sum(vip$padj_corr < 0.05, na.rm = TRUE)),
    row_out("STAT1 score after", 4.90, nes("STAT1", "NES_corr")),
    row_out("NR2F1 score after", -6.44, nes("NR2F1", "NES_corr")),
    row_out("RELA score after", 2.77, nes("RELA", "NES_corr")))
  say(sprintf("  --> %d of %d checks match v5", sum(ok), length(ok)))

  # Safety copy of the robust-gene list, plus duplicate checks
  g <- aud[aud$status_detail == "Cell-intrinsic, same direction", ]
  say("  Gene list: ", nrow(g), " rows | duplicate gene IDs: ", sum(duplicated(g$gene_id)),
      " | without a symbol: ", sum(is.na(g$gene_symbol) | !nzchar(g$gene_symbol)),
      " | duplicate symbols: ", sum(duplicated(g$gene_symbol[!is.na(g$gene_symbol) & nzchar(g$gene_symbol)])))
  gf <- file.path(out, sprintf("adjustment_robust_genes_folder%d.csv", k))
  write.csv(g[order(g$padj_c), ], gf, row.names = FALSE)
  say("  Copy saved: ", gf, " | md5 ", unname(tools::md5sum(gf)))
}
if (length(audits) == 0) {
  say("No saved v5 results in the folders searched. If they are on another\n",
      "computer or drive, add that folder to SEARCH_DIRS and run again.")
}


# ---- 8. Finish -------------------------------------------------
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
say("\n=== DONE ===")
say("Report: ", log_file)
say("Paste the whole report into the chat, or attach the file.")
