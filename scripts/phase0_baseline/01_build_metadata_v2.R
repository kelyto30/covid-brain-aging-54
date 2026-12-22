# ================================================================
# Phase 0, script 01 - Build corrected donor metadata (version 2)
# Project: COVID-19 frontal cortex, GSE188847
# Save as: scripts/phase0_baseline/01_build_metadata_v2.R
# ----------------------------------------------------------------
# WHY
#   data/GSE188847_metadata_clean.csv has two problems:
#     1. Its `diagnosis` column labels all nine ICU/VENT donors COVID19.
#     2. It omits public covariates that Aim 1 needs: library batch,
#        matching group, postmortem interval (PMI) and illness course.
#   Two "Old" donors are also COVID-19 controls. Treating them as
#   separate people would be pseudoreplication.
#
# WHAT IT DOES
#   Reads the existing file, two tables published by the original
#   authors, and GEO's file list. Checks that they agree donor by donor,
#   then writes a NEW file. The original CSV is never changed.
#
# INPUT   data/GSE188847_metadata_clean.csv              (in the repo)
#         data/external/*                 (downloaded here if missing)
# OUTPUT  data/GSE188847_metadata_v2.csv
#         data/GSE188847_metadata_v2_dictionary.csv
#
# RUN     In RStudio, open the repository folder as the working
#         directory, then:  source("scripts/phase0_baseline/01_build_metadata_v2.R")
# NEEDS   Base R only. Under 100 KB of downloads. A few seconds.
#
# SOURCE  Mavrikaki et al., Nature Aging 2022,
#         doi:10.1038/s43587-022-00321-w. Tables from
#         github.com/jonathandlee12/covid19-brain (MIT licence).
# ================================================================


# ---- 1. Paths --------------------------------------------------
in_csv   <- file.path("data", "GSE188847_metadata_clean.csv")
out_csv  <- file.path("data", "GSE188847_metadata_v2.csv")
out_dict <- file.path("data", "GSE188847_metadata_v2_dictionary.csv")
ext_dir  <- file.path("data", "external")

if (!file.exists(in_csv)) {
  stop("Cannot find ", in_csv, ".\nSet the working directory to the ",
       "repository root (Session > Set Working Directory) and try again.")
}
if (file.exists(out_csv) || file.exists(out_dict)) {
  stop("The version 2 metadata already exists. Nothing was overwritten.\n",
       "Move ", out_csv, " and ", out_dict, " first if you want a rebuild.")
}
if (!dir.exists(ext_dir)) dir.create(ext_dir, recursive = TRUE)


# ---- 2. Source tables, pinned to one version and checksum ------
commit <- "f4472edd54e7ec37620af6c2079e3f9667536f1c"
base   <- paste0("https://raw.githubusercontent.com/jonathandlee12/",
                 "covid19-brain/", commit, "/")
src <- data.frame(
  file = c("TableS1_covid.csv", "TableS1_aging.csv", "GSE188847_filelist.txt"),
  url  = c(paste0(base, "TableS1_covid.csv"),
           paste0(base, "TableS1_aging.csv"),
           paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE188nnn/",
                  "GSE188847/suppl/filelist.txt")),
  md5  = c("60eea8ee8aada311a724b02515a18b27",
           "5c65bd07e981e7b28251aee11e6196f4",
           "1305a6e6244493ee8b859eb7a473738d"),
  stringsAsFactors = FALSE)

for (i in seq_len(nrow(src))) {
  dest <- file.path(ext_dir, src$file[i])
  if (!file.exists(dest)) {
    download.file(src$url[i], dest, mode = "wb", quiet = TRUE)
  }
  if (!identical(unname(tools::md5sum(dest)), src$md5[i])) {
    stop("Checksum mismatch for ", dest, ".\nThe download is incomplete or ",
         "the source has changed. Delete that file, rerun, and tell me if ",
         "it happens twice.")
  }
}
cat("Source tables present and checksums match.\n")


# ---- 3. Read everything as text --------------------------------
# Stray non-ASCII bytes in the authors' file become spaces, so the result
# does not depend on the computer's language settings.
read_txt <- function(f) {
  tx <- iconv(readLines(f, warn = FALSE), from = "latin1", to = "ASCII", sub = " ")
  x  <- read.csv(text = tx, colClasses = "character", check.names = FALSE,
                 na.strings = character(0))
  names(x) <- trimws(names(x))
  x[nzchar(names(x))]
}
old   <- read.csv(in_csv, stringsAsFactors = FALSE)
covid <- read_txt(file.path(ext_dir, "TableS1_covid.csv"))
aging <- read_txt(file.path(ext_dir, "TableS1_aging.csv"))
covid <- covid[nzchar(trimws(covid[["Sample ID"]])), ]
aging <- aging[nzchar(trimws(aging[["Sample ID"]])), ]
stopifnot(nrow(old) == 73, nrow(covid) == 54, nrow(aging) == 20)


# ---- 4. Link GSM accessions to the authors' sample names -------
# GEO file names look like GSM5690952_COVID1.salmon.sf.txt.gz
fl  <- readLines(file.path(ext_dir, "GSE188847_filelist.txt"))
nm  <- regmatches(fl, regexpr("GSM[0-9]+_[^[:space:]]+", fl))
gsm <- sub("_.*$", "", nm)
sid <- sub("\\.salmon.*$", "", sub("^GSM[0-9]+_", "", nm))
stopifnot(length(gsm) == 94, !anyDuplicated(gsm))
old$sample_id <- sid[match(old$geo_accession, gsm)]
stopifnot(!anyNA(old$sample_id))


# ---- 5. Put the two author tables into one shape ---------------
num <- function(x) suppressWarnings(as.numeric(gsub("~", "", trimws(x))))
sex1 <- function(x) substr(toupper(trimws(x)), 1, 1)

a <- data.frame(
  sample_id        = trimws(covid[["Sample ID"]]),
  a_group          = trimws(covid[["Group"]]),
  a_age            = num(covid[["Age (years)"]]),
  a_sex            = sex1(covid[["Sex"]]),
  library_batch    = trimws(covid[["Library prep batch"]]),
  matching_group   = trimws(covid[["Age/Sex Matching Group, RNA-seq analysis"]]),
  pmi_hours        = num(covid[["Postmortem Interval (PMI)"]]),
  hospital_stay_reported = trimws(covid[["Hospitalization (days)"]]),
  icu_reported     = trimws(covid[["Time spent in ICU (days)"]]),
  illness_reported = trimws(covid[["COVID-19 Illness (days from symptom onset or positive test)"]]),
  neuro_history    = trimws(covid[["NeuroHx"]]),
  stringsAsFactors = FALSE)

b <- data.frame(
  sample_id        = trimws(aging[["Sample ID"]]),
  a_group          = trimws(aging[["Group"]]),
  a_age            = num(aging[["Age (years)"]]),
  a_sex            = sex1(aging[["Sex"]]),
  library_batch    = trimws(aging[["Library prep batch"]]),
  matching_group   = NA_character_,
  pmi_hours        = num(aging[["Postmortem Interval (PMI)"]]),
  hospital_stay_reported = NA_character_,
  icu_reported     = NA_character_,
  illness_reported = NA_character_,
  neuro_history    = trimws(aging[["Clinical brain diagnosis"]]),
  stringsAsFactors = FALSE)
auth <- rbind(a, b)
auth$matching_group[auth$matching_group %in% c("N/A", "")] <- NA

# The authors state which "Old" samples are the same person as a control.
note <- aging[["Notes"]]
hit  <- grepl("same with CONTROL[0-9]+", note)
dup  <- data.frame(
  sample_id = trimws(aging[["Sample ID"]])[hit],
  same_as   = sub("^.*same with (CONTROL[0-9]+).*$", "\\1", note[hit]),
  stringsAsFactors = FALSE)


# ---- 6. Merge, then test agreement before trusting it ----------
m <- merge(old, auth, by = "sample_id", all.x = TRUE, sort = FALSE)
m <- m[match(old$geo_accession, m$geo_accession), ]
if (anyNA(m$a_group)) stop("Not in the authors' tables: ",
                           paste(m$sample_id[is.na(m$a_group)], collapse = ", "))
bad <- m$group != m$a_group | m$age != m$a_age | m$sex != m$a_sex
if (any(bad)) {
  print(m[bad, c("sample_id", "group", "a_group", "age", "a_age", "sex", "a_sex")])
  stop("Group, age or sex disagree between sources. Resolve before continuing.")
}
cat("Group, age and sex agree for all", nrow(m), "samples.\n")


# ---- 7. Build the corrected table ------------------------------
is_covid <- m$group == "COVID-19"
same     <- dup$same_as[match(m$sample_id, dup$sample_id)]

v2 <- data.frame(
  geo_accession     = m$geo_accession,
  sample_id         = m$sample_id,
  donor_id          = ifelse(is.na(same), m$sample_id, same),
  group             = m$group,
  sars_cov_2_status = ifelse(is_covid, "positive", "not_reported_positive"),
  age               = m$age,
  sex               = m$sex,
  library_batch     = m$library_batch,
  matching_group    = m$matching_group,
  pmi_hours         = m$pmi_hours,
  # Numeric only for cases: control entries mix minutes, hours and "unknown".
  icu_days_cases      = ifelse(is_covid, num(m$icu_reported), NA),
  hospital_days_cases = ifelse(is_covid, num(m$hospital_stay_reported), NA),
  illness_days_cases  = ifelse(is_covid, num(m$illness_reported), NA),
  illness_days_approx = ifelse(is_covid, grepl("~", m$illness_reported), NA),
  ad_diagnosis      = grepl("Alzheimer", m$neuro_history),
  neuro_history     = m$neuro_history,
  duplicate_of      = same,
  in_v5_comparison  = m$group %in% c("COVID-19", "Control"),
  stringsAsFactors  = FALSE)


# ---- 8. Checks that must pass before the file is written -------
stopifnot(
  nrow(v2) == 73, !anyDuplicated(v2$geo_accession),
  sum(v2$group == "COVID-19") == 22, sum(v2$group == "Control") == 23,
  sum(v2$group == "ICU/VENT") == 9,  sum(v2$group == "Young") == 10,
  sum(v2$group == "Old") == 9,       sum(v2$in_v5_comparison) == 45,
  all(v2$library_batch %in% LETTERS[1:5]), !anyNA(v2$pmi_hours),
  !anyNA(v2$icu_days_cases[is_covid]), !anyNA(v2$illness_days_cases[is_covid]),
  # A duplicated donor must match the control it duplicates.
  all(mapply(function(s, d) {
    i <- match(s, v2$sample_id); j <- match(d, v2$sample_id)
    v2$age[i] == v2$age[j] && v2$sex[i] == v2$sex[j]
  }, v2$sample_id[!is.na(v2$duplicate_of)],
     v2$duplicate_of[!is.na(v2$duplicate_of)])))


# ---- 9. Write --------------------------------------------------
dict <- data.frame(column = names(v2), meaning = c(
  "GEO sample accession",
  "Sample name used by the original authors and in the GEO file name",
  "Person. Two Old samples share a donor_id with a control",
  "Study group: COVID-19, Control, ICU/VENT, Old or Young",
  "Positive for the 22 cases. Others are not reported positive; most were not described as tested",
  "Age at death, years", "Sex, F or M",
  "Library preparation batch, A to E. All ICU/VENT samples are E; no other group is",
  "Authors' age and sex matching group. Missing for unmatched samples",
  "Postmortem interval, hours",
  "Days in ICU, cases only", "Days in hospital, cases only",
  "Days from symptom onset or first positive test, cases only",
  "TRUE where the authors marked illness days as approximate",
  "TRUE if the authors list an Alzheimer's disease diagnosis",
  "Neurological history as reported by the authors",
  "Control sample from the same person, if any",
  "TRUE for the 45 samples in the manuscript v5 comparison"),
  stringsAsFactors = FALSE)
stopifnot(nrow(dict) == ncol(v2))

write.csv(v2,   out_csv,  row.names = FALSE, na = "")
write.csv(dict, out_dict, row.names = FALSE)


# ---- 10. Summary: paste everything below back into the chat ----
cat("\n================ METADATA V2 SUMMARY ================\n")
cat("Rows:", nrow(v2), "| unique donors:", length(unique(v2$donor_id)), "\n\n")
cat("Samples by group and library batch:\n")
print(table(v2$group, v2$library_batch))
cat("\nPostmortem interval in hours, mean by group:\n")
print(round(tapply(v2$pmi_hours, v2$group, mean), 1))
cat("\nDuplicate donors:\n")
print(v2[!is.na(v2$duplicate_of), c("geo_accession", "sample_id", "duplicate_of", "age", "sex")],
      row.names = FALSE)
cat("\nCases with 1 ICU day or less:", sum(v2$icu_days_cases <= 1, na.rm = TRUE),
    "| cases 60 or more days from onset:", sum(v2$illness_days_cases >= 60, na.rm = TRUE), "\n")
cat("Written:", out_csv, "\nWritten:", out_dict, "\n")
cat("Original file unchanged:", in_csv, "\n")
cat("=====================================================\n")
