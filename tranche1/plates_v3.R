# ---- BIOSCAN QC version 3.0, full rerun: plate and well names (inserted into the Rmd by apply_v3run.py) ----
# Plate = mBRAVE's Sample Plate ID, tidied; well = the last _A1-style part of the label (letter A-P, 1-2 digits, then
# "_" or the end). Fallback for a missing plate: the label before the well. Labels seen in batches 3-66 and the PCR
# test batches: HIRW_008_H11, TOL-BGKU-030_E8, MOZZ00000964A_D4, JHGS-002_B11, BSN_183_A_E7, BSN_161_A_45cycles_F7,
# FRBX_025_rpt_E10, FRBX_003-SDC_E10, CONTROL_NEG_Q4_E1, CONTROL_NEG_CB1_Q2_A10, EDTA_PLATE_B8,
# CONTROL_NEG_SQPP-42669-V_H10, NBGW_120_C1_batch39_50nL.
suppressPackageStartupMessages(library(stringr))
v3_plate <- function(spid, label) {
  p <- trimws(as.character(spid))
  p <- sub("^CONTROL_(NEG_|POS_)?(LYSATE_)?", "", p)   # early lab control plates (CONTROL_NEG_Q4 -> Q4)
  p <- gsub(" *\\(rpt\\)", "_rpt", p)                   # FRBX_025 (rpt) -> FRBX_025_rpt
  p <- gsub("[[:space:]]+", "_", p)
  lab <- gsub("CONTROL_NEG_LYSATE_|CONTROL_NEG_|CONTROL_POS_LYSATE_|CONTROL_POS_|CONTROL_", "", as.character(label))
  fb <- str_extract(lab, "^.*?(?=_[A-P][0-9]{1,2}(_|$))")
  ifelse(is.na(p) | p %in% c("", "NA", "#N/A", "None"), fb, p)
}
v3_well_part <- function(label, part) {
  m <- str_match_all(as.character(label), "_([A-P])([0-9]{1,2})(?=_|$)")
  vapply(m, function(x) if (nrow(x)) x[nrow(x), part] else NA_character_, character(1))
}
v3_well_letter <- function(label) v3_well_part(label, 2)
v3_well_number <- function(label) as.integer(v3_well_part(label, 3))
# The real specimen behind a label, and what kind of extra run it was. Within a batch the QC keeps every label (and
# its physical plate) separate, e.g. FRBX_025 and FRBX_025_rpt are two plates in batch3 and their wells must not
# collide; specimen_id and run_variant let the concordance compare all runs of one specimen.
#   FRBX_025_rpt_E10          -> FRBX_025_E10, "rpt"
#   FRBX_003-SDC_E10          -> FRBX_003_E10, "SDC"
#   BSN_161_A_45cycles_F7     -> BSN_161_A_F7, "45cycles"
#   BSN_052_A_50nL_B12        -> BSN_052_A_B12, "50nL"
#   NBGW_120_C1_batch39_50nL  -> NBGW_120_C1, "batch39_50nL"
#   controls keep their CONTROL_ prefix; other labels are their own specimen_id with run_variant ""
V3_PLATE_SUFFIX <- "(_rpt|-SDC|_[0-9]+cycles|_[0-9]+nL)+$"
v3_specimen_parts <- function(label) {
  label <- as.character(label)
  m <- str_match(label, "^(.*)_([A-P][0-9]{1,2})((?:_[^_].*)?)$")   # plate part, well, text after the well
  n <- nrow(m)
  out <- data.frame(specimen_id = label, run_variant = rep("", n), stringsAsFactors = FALSE)
  ok <- !is.na(m[, 1])
  # the well must be the LAST _A1 part: if the tail itself holds a well, the regex took an earlier one
  ok <- ok & !grepl("_[A-P][0-9]{1,2}(_|$)", m[, 4])
  plate <- m[ok, 2]; well <- m[ok, 3]; tail <- sub("^_", "", m[ok, 4])
  base <- sub(V3_PLATE_SUFFIX, "", plate)
  suf <- substring(plate, nchar(base) + 1)
  suf <- gsub("[_-]", "_", sub("^[_-]", "", suf))
  variant <- ifelse(nzchar(suf) & nzchar(tail), paste(suf, tail, sep = "_"), paste0(suf, tail))
  out$specimen_id[ok] <- paste(base, well, sep = "_")
  out$run_variant[ok] <- variant
  out
}
v3_specimen_id <- function(label) v3_specimen_parts(label)$specimen_id
v3_run_variant <- function(label) v3_specimen_parts(label)$run_variant
# ---- end of plate and well names ----
