# Tests for plates_v3.R (plate and well names). Run as a small job:
#   bsub -q normal -n 1 -M 1000 -R "select[mem>1000] rusage[mem=1000]" -o logs/test_plates.%J.out \
#     "module load HGI/softpack/users/aw43/aw43_bioscan-aw43_bioscan-4-aw43_bioscan-4/1 && Rscript test_plates_v3.R"
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
source(file.path(here, "plates_v3.R"))
cases <- read.table(text = "
label                                 spid                 plate                letter number
HIRW_008_H11                          HIRW_008             HIRW_008             H      11
TOL-BGKU-030_E8                       TOL-BGKU-030         TOL-BGKU-030         E      8
CONTROL_POS_TOL-BGEG-098_G12          TOL-BGEG-098         TOL-BGEG-098         G      12
MOZZ00000964A_D4                      MOZZ00000964A        MOZZ00000964A        D      4
CONTROL_NEG_LYSATE_MOZZ00000840A_H12  MOZZ00000840A        MOZZ00000840A        H      12
JHGS-002_B11                          JHGS-002             JHGS-002             B      11
BSN_183_A_E7                          BSN_183_A            BSN_183_A            E      7
BSN_161_A_45cycles_F7                 BSN_161_A_45cycles   BSN_161_A_45cycles   F      7
CONTROL_NEG_BSN_052_A_100nL_H1        BSN_052_A_100nL      BSN_052_A_100nL      H      1
FRBX_003-SDC_E10                      FRBX_003-SDC         FRBX_003-SDC         E      10
CONTROL_NEG_Q4_E1                     CONTROL_NEG_Q4       Q4                   E      1
CONTROL_NEG_CB1_Q2_A10                CONTROL_NEG_CB1_Q2   CB1_Q2               A      10
CONTROL_NEG_EDTA_PLATE_A9             EDTA_PLATE           EDTA_PLATE           A      9
CONTROL_NEG_SQPP-42669-V_H10          SQPP-42669-V         SQPP-42669-V         H      10
CONTROL_POS_SQPP-102569-R_G12         CAMP_219             CAMP_219             G      12
NBGW_120_C1_batch39_50nL              NBGW_120             NBGW_120             C      1
CONTROL_POS_EWTA_029_G12_batch39_50nL EWTA_029             EWTA_029             G      12
TOL-BGEP-011_D9                       NA                   TOL-BGEP-011         D      9
", header = TRUE, stringsAsFactors = FALSE, na.strings = "NA")
# FRBX_025 (rpt) has a space, so it is tested separately
cases <- rbind(cases, data.frame(label = "FRBX_025_rpt_E10", spid = "FRBX_025 (rpt)", plate = "FRBX_025_rpt",
                                 letter = "E", number = 10))
got_p <- v3_plate(cases$spid, cases$label); got_l <- v3_well_letter(cases$label); got_n <- v3_well_number(cases$label)
ok <- TRUE
for (i in seq_len(nrow(cases))) {
  pass <- identical(got_p[i], cases$plate[i]) && identical(got_l[i], cases$letter[i]) && identical(got_n[i], as.integer(cases$number[i]))
  ok <- ok && pass
  cat(sprintf("%-4s %-38s plate %-20s well %s%s\n", if (pass) "PASS" else "FAIL", cases$label[i], got_p[i], got_l[i], got_n[i]))
}
# specimen_id and run_variant
sp <- read.table(text = "
label                                  specimen                     variant
FRBX_025_rpt_E10                       FRBX_025_E10                 rpt
FRBX_003-SDC_E10                       FRBX_003_E10                 SDC
BSN_161_A_45cycles_F7                  BSN_161_A_F7                 45cycles
BSN_052_A_50nL_B12                     BSN_052_A_B12                50nL
NBGW_120_C1_batch39_50nL               NBGW_120_C1                  batch39_50nL
CONTROL_POS_EWTA_029_G12_batch39_50nL  CONTROL_POS_EWTA_029_G12     batch39_50nL
CONTROL_NEG_BSN_160_A_45cycles_H12     CONTROL_NEG_BSN_160_A_H12    45cycles
HIRW_008_H11                           HIRW_008_H11                 -
TOL-BGKU-030_E8                        TOL-BGKU-030_E8              -
BSN_183_A_E7                           BSN_183_A_E7                 -
CONTROL_NEG_SQPP-42669-V_H10           CONTROL_NEG_SQPP-42669-V_H10 -
", header = TRUE, stringsAsFactors = FALSE)
sp$variant[sp$variant == "-"] <- ""
gs <- v3_specimen_id(sp$label); gv <- v3_run_variant(sp$label)
for (i in seq_len(nrow(sp))) {
  pass <- identical(gs[i], sp$specimen[i]) && identical(gv[i], sp$variant[i])
  ok <- ok && pass
  cat(sprintf("%-4s %-38s specimen %-28s variant %s\n", if (pass) "PASS" else "FAIL", sp$label[i], gs[i], gv[i]))
}
cat(if (ok) "ALL TESTS PASSED\n" else "SOME TESTS FAILED\n")
if (!ok) quit(status = 1)
