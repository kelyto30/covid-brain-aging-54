# ================================================================
# Phase 0, script 02 - Find the transcript-to-gene file behind v5
# Project: COVID-19 frontal cortex, GSE188847
# Save as: scripts/phase0_baseline/02_identify_v5_mapping.R
# ----------------------------------------------------------------
# WHY
#   The saved results match manuscript v5, but the tx2gene.csv stored
#   next to them does not produce those numbers. Another file did.
#
# HOW IT WORKS
#   A sample's library size is the sum of the reads on every transcript
#   that the mapping file recognises. Each mapping therefore leaves a
#   fingerprint: 54 library sizes. This script recomputes them for each
#   mapping file on this computer and compares them with the saved ones.
#   It then rebuilds the gene filter and compares the gene lists.
#   tximport's gene counts are plain sums of transcript reads, so base R
#   gives the same totals.
#
#   It edits and deletes nothing, installs nothing and uses no internet.
#
# OUTPUT  outputs/phase0_mapping_<date-time>/   (ignored by Git)
# RUN     In R, with the working directory at the repository root:
#         source("scripts/phase0_baseline/02_identify_v5_mapping.R")
# NEEDS   Base R only. Roughly 2 to 5 minutes, under 1 GB of memory.
# ================================================================


# ---- 1. SETTINGS -----------------------------------------------
# Folders searched for results, mapping files and scripts.
SEARCH_DIRS <- c("~/Documents", "~/Desktop", "~/Downloads")
# Folder holding the GSM*.salmon.sf.txt.gz files. Leave NULL to search.
QUANTS_OVERRIDE <- NULL


# ---- 2. Safety and helpers -------------------------------------
if (!file.exists("config.R") || !dir.exists("scripts")) {
  stop("Set the working directory to the repository root first.")
}
out <- file.path("outputs", paste0("phase0_mapping_", format(Sys.time(), "%Y%m%d_%H%M%S")))
dir.create(out, recursive = TRUE)
log_file <- file.path(out, "phase0_mapping_report.txt")
say <- function(...) {
  x <- paste0(...)
  cat(x, "\n", sep = "")
  cat(x, "\n", sep = "", file = log_file, append = TRUE)
}
home  <- normalizePath("~")
short <- function(p) sub(home, "~", p, fixed = TRUE)
dirs  <- path.expand(SEARCH_DIRS)
dirs  <- unique(normalizePath(dirs[dir.exists(dirs)]))
run_find <- function(args) {
  h <- tryCatch(suppressWarnings(system2("find", args, stdout = TRUE, stderr = FALSE)),
                error = function(e) character(0))
  h <- as.character(h)
  sort(unique(normalizePath(h[file.exists(h)])))
}
find_files <- function(pattern) {
  sort(unique(unlist(lapply(dirs, function(d)
    run_find(c(shQuote(d), "-type", "f", "-iname", shQuote(pattern)))))))
}
strip <- function(x) sub("\\.[0-9]+$", "", x)      # ENST0001.4 -> ENST0001


# ---- 3. Saved v5 results ---------------------------------------
say("=== 1. SAVED RESULTS ===")
aud <- find_files("step9_composition_audit_all_DEGs.csv")
aud <- aud[file.exists(file.path(dirname(aud), "library_sizes_n54.csv")) &
             file.exists(file.path(dirname(aud), "DEG_results_n45_raw_Wald.csv"))]
if (length(aud) != 1) {
  stop("Expected one saved results folder, found ", length(aud), ":\n",
       paste(short(aud), collapse = "\n"))
}
tab   <- dirname(aud)
lib   <- read.csv(file.path(tab, "library_sizes_n54.csv"), stringsAsFactors = FALSE)
de    <- read.csv(file.path(tab, "DEG_results_n45_raw_Wald.csv"), stringsAsFactors = FALSE)
genes <- unique(strip(de$gene_id))
say("Folder: ", short(tab))
say("Samples: ", nrow(lib), " | genes kept: ", length(genes))
say("When each result was saved:")
res_files <- list.files(dirname(tab), pattern = "\\.(csv|rds)$", recursive = TRUE, full.names = TRUE)
res_files <- res_files[order(file.mtime(res_files))]
for (f in res_files) {
  say("  ", format(file.mtime(f), "%Y-%m-%d %H:%M"), "  ", basename(f))
}


# ---- 4. Which scripts mention a mapping --------------------------
say("\n=== 2. SCRIPT LINES THAT NAME A MAPPING ===")
scr <- c(find_files("*.R"), find_files("*.Rmd"), find_files(".Rhistory"))
scr <- scr[!grepl("phase0_baseline|/renv/|/library/", scr) & file.size(scr) < 2e6]
pat <- paste0("tx2gene.*(<-|read|=).*(read|csv|rds|select|transcripts|getBM|file\\.path)|",
              "ignoreTxVersion|EnsDb\\.|makeTxDb|useEnsembl|useMart|AnnotationHub\\(")
n_hit <- 0
seen  <- character(0)
for (f in scr) {
  x <- tryCatch(iconv(readLines(f, warn = FALSE), "latin1", "ASCII", sub = " "),
                error = function(e) character(0))
  i <- grep(pat, x)
  if (length(i) == 0) next
  key <- paste(trimws(x[i]), collapse = "|")
  if (key %in% seen) { say("  ", short(f), "  (same lines as a file above)"); next }
  seen <- c(seen, key); n_hit <- n_hit + 1
  say("  ", short(f), "  [", format(file.mtime(f), "%Y-%m-%d"), "]")
  for (j in head(i, 8)) say("     ", j, ": ", substr(trimws(x[j]), 1, 130))
}
if (n_hit == 0) say("  none found")
ip <- installed.packages()[, "Version"]
an <- grep("^EnsDb|^TxDb|^AnnotationHub$|^biomaRt$|^ensembldb$|^GenomicFeatures$", names(ip), value = TRUE)
say("Annotation packages installed: ",
    if (length(an)) paste(paste(an, ip[an]), collapse = ", ") else "none")


# ---- 5. Salmon files -------------------------------------------
say("\n=== 3. SALMON FILES ===")
if (is.null(QUANTS_OVERRIDE)) {
  hit <- run_find(c(shQuote(home), "-path", shQuote(file.path(home, "Library")), "-prune",
                    "-o", "-type", "f", "-name", shQuote("GSM5690952_*.gz"), "-print"))
  qdirs <- unique(dirname(hit))
} else {
  qdirs <- normalizePath(path.expand(QUANTS_OVERRIDE))
}
sample_files <- function(d) {
  f <- list.files(d, pattern = "^GSM.*\\.gz$", full.names = TRUE)
  names(f) <- sub("^GSM[0-9]+_", "", sub("\\.salmon.*$", "", basename(f)))
  f[names(f) %in% lib$sample]
}
ok <- vapply(qdirs, function(d) length(sample_files(d)) == nrow(lib), logical(1))
for (d in qdirs) say("  ", short(d), " | matching samples: ", length(sample_files(d)))
if (!any(ok)) {
  stop("No folder with all ", nrow(lib), " Salmon files was found.\n",
       "Put its path in QUANTS_OVERRIDE at the top of this script and run again.")
}
files <- sample_files(qdirs[ok][1])[lib$sample]
say("Using: ", short(qdirs[ok][1]))


# ---- 6. Read transcript reads, one sample at a time --------------
cat("Reading 54 Salmon files. This is the slow part...\n")
first <- read.delim(files[[1]], stringsAsFactors = FALSE)
stopifnot(all(c("Name", "NumReads") %in% names(first)))
tx_id <- first$Name
cls   <- ifelse(names(first) %in% c("Name"), "character",
                ifelse(names(first) == "NumReads", "numeric", "NULL"))
reads <- matrix(0, length(tx_id), length(files), dimnames = list(NULL, names(files)))
for (s in seq_along(files)) {
  q <- read.delim(files[[s]], colClasses = cls)
  if (!identical(q$Name, tx_id)) q <- q[match(tx_id, q$Name), ]
  if (anyNA(q$NumReads)) stop("Transcripts differ between samples: ", names(files)[s])
  reads[, s] <- q$NumReads
  if (s %% 9 == 0) cat("  ", s, "of", length(files), "\n")
}
say("Transcripts per sample: ", format(length(tx_id), big.mark = ","))


# ---- 7. Test every mapping ---------------------------------------
say("\n=== 4. MAPPING TEST ===")
cand <- find_files("*tx2gene*")
cand <- cand[grepl("\\.(csv|tsv|txt|rds)$", cand, ignore.case = TRUE)]
cand <- cand[!duplicated(unname(tools::md5sum(cand)))]

load_map <- function(f) {
  m <- if (grepl("rds$", f, ignore.case = TRUE)) readRDS(f) else
    read.table(f, header = TRUE, sep = if (grepl("csv$", f, ignore.case = TRUE)) "," else "\t",
               quote = "\"", comment.char = "", fill = TRUE, stringsAsFactors = FALSE)
  m <- as.data.frame(m, stringsAsFactors = FALSE)
  share <- function(p) vapply(m, function(v) mean(grepl(p, as.character(v))), numeric(1))
  it <- which.max(share("^ENST")); ig <- which.max(share("^ENSG"))
  if (max(share("^ENST")) < 0.5 || max(share("^ENSG")) < 0.5) stop("no transcript and gene ID columns")
  list(tx = as.character(m[[it]]), gene = as.character(m[[ig]]), cols = names(m))
}

rows <- list()
for (f in cand) {
  m <- tryCatch(load_map(f), error = function(e) { say("  skipped ", short(f), ": ", conditionMessage(e)); NULL })
  if (is.null(m)) next
  say("\n  ", short(f))
  say("     columns: ", paste(m$cols, collapse = ", "))
  for (mode in c("exact versions", "versions ignored")) {
    idx <- if (mode == "exact versions") match(tx_id, m$tx) else match(strip(tx_id), strip(m$tx))
    g   <- strip(m$gene[idx])
    use <- !is.na(g) & nzchar(g)
    size <- colSums(reads[use, , drop = FALSE]) / 1e6
    gap  <- max(abs(size - lib$lib_size_M))
    gm   <- rowsum(reads[use, , drop = FALSE], g[use])
    kept <- rownames(gm)[rowSums(round(gm) >= 10) >= 5]
    exact <- gap < 1e-5 && setequal(kept, genes)
    say(sprintf("     %-17s unmapped %6s | largest library %.2f | biggest gap %.5f M | genes kept %s | shared with v5 %s  %s",
                mode, format(sum(!use), big.mark = ","), max(size), gap,
                format(length(kept), big.mark = ","),
                format(length(intersect(kept, genes)), big.mark = ","),
                if (exact) "<== EXACT MATCH" else ""))
    rows[[length(rows) + 1]] <- data.frame(
      file = short(f), md5 = unname(tools::md5sum(f)), mode = mode,
      unmapped = sum(!use), largest_library_M = max(size), biggest_gap_M = gap,
      genes_kept = length(kept), shared_with_v5 = length(intersect(kept, genes)),
      v5_genes_absent_from_map = sum(!genes %in% strip(m$gene)), exact_match = exact)
  }
}
rm(reads); invisible(gc())
res <- do.call(rbind, rows)
write.csv(res, file.path(out, "mapping_test.csv"), row.names = FALSE)


# ---- 8. Verdict ------------------------------------------------
say("\n=== 5. VERDICT ===")
say("Saved v5 results: largest library ", sprintf("%.2f", max(lib$lib_size_M)),
    " | genes kept ", format(length(genes), big.mark = ","))
if (any(res$exact_match)) {
  w <- res[res$exact_match, ]
  for (i in seq_len(nrow(w))) say("FOUND: ", w$file[i], " (", w$mode[i], ")\n       md5 ", w$md5[i])
} else {
  b <- res[order(res$biggest_gap_M), ][1, ]
  say("NOT FOUND. Closest: ", b$file, " (", b$mode, "), biggest gap ",
      sprintf("%.5f", b$biggest_gap_M), " million reads.")
  say("v5 genes missing from that file: ", b$v5_genes_absent_from_map)
}
say("\n=== DONE ===")
say("Report: ", log_file)
