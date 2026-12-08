#--------------------------------------------------------------------------------------
#
#    test-smr_align_freq_to_ref.R
#      - Used in smr_format_gwas.R and smr_create_query.R (function in smr_functions.R;
#        needs check_snp_frq() and report_snp_qc() from gwas_functions.R)
#
#--------------------------------------------------------------------------------------

library(testthat)
suppressMessages({
  library(dplyr)
  library(tibble)
})

# Run without the function's log output (messages and the printed QC table)
align_quiet <- function(...) {
  out <- NULL
  invisible(capture.output(out <- suppressMessages(align_freq_to_ref(...))))
  out
}

# Reference .frq as read in the scripts (all character except MAF)
frq <- tribble(
  ~CHR, ~SNP,  ~A1, ~A2, ~MAF, ~NCHROBS,
  "1",  "rs1", "A", "G", 0.1,  1006L,
  "1",  "rs2", "C", "T", 0.2,  1006L,
  "1",  "rs3", "G", "A", 0.3,  1006L,
  "2",  "rs4", "T", "C", 0.4,  1006L,
  "1",  "rs6", "A", "G", 0.1,  1006L
)

# rs1 same alleles, rs2 swapped, rs3 different alleles, rs4 on another chromosome in
# the GWAS (no CHR + SNP match), rs5 absent from the reference, rs6 frequency 0.3
# away from 1000G. FRQ is the GWAS's own frequency of its A1
gwas <- tribble(
  ~SNP,  ~CHR, ~A1, ~A2, ~FRQ, ~b,
  "rs1", "1",  "A", "G", 0.12, 0.1,
  "rs2", "1",  "T", "C", 0.78, -0.2,
  "rs3", "1",  "C", "T", 0.3,  0.3,
  "rs4", "1",  "T", "C", 0.4,  0.4,
  "rs5", "1",  "A", "G", 0.5,  0.5,
  "rs6", "1",  "A", "G", 0.4,  0.6
)

test_that("QC status and frequency follow the A1 of the input table", {
  out <- align_quiet(gwas, frq, by = c("CHR", "SNP"), freq_col = "freq", data_frq_col = "FRQ")
  expect_equal(out$qc_status, c("pass", "pass", "allele_mismatch", "not_in_ref",
                                "not_in_ref", "frq_diff"))
  expect_equal(out$freq, c(0.1, 0.8, NA, NA, NA, NA))
})

test_that("max_frq_diff is passed to the check", {
  out <- align_quiet(gwas, frq, by = c("CHR", "SNP"), freq_col = "freq", data_frq_col = "FRQ",
                     max_frq_diff = 1)
  expect_equal(out$qc_status[6], "pass")
  expect_equal(out$freq[6], 0.1)
})

test_that("alleles and effects are not changed", {
  out <- align_quiet(gwas, frq, by = c("CHR", "SNP"), freq_col = "freq", data_frq_col = "FRQ")
  expect_equal(out$A1, gwas$A1)
  expect_equal(out$A2, gwas$A2)
  expect_equal(out$b, gwas$b)
})

test_that("reference columns are dropped and row order is kept", {
  out <- align_quiet(gwas, frq, by = c("CHR", "SNP"), freq_col = "freq", data_frq_col = "FRQ")
  expect_equal(names(out), c(names(gwas), "qc_status", "freq"))
  expect_equal(out$SNP, gwas$SNP)
})

test_that("joining by SNP alone matches across chromosomes (eQTL mode)", {
  eqtl <- gwas |> select(SNP, A1, A2, b, af = FRQ)
  out <- align_quiet(eqtl, frq, by = "SNP", freq_col = "Freq", data_frq_col = "af")
  # rs4 matches on SNP alone; T/C at 0.4 vs 1000G T at 0.4
  expect_equal(out$qc_status[4], "pass")
})

test_that("the log reports the QC table under the label", {
  invisible(capture.output(
    expect_message(align_freq_to_ref(gwas, frq, by = c("CHR", "SNP"), freq_col = "freq",
                                     data_frq_col = "FRQ", label = "GWAS"),
                   "=== GWAS SNP QC against 1000G \\(6 SNPs in\\) ===")
  ))
})

# Strand-ambiguous SNPs: rs10 swapped labels, same strand (kept), rs11 opposite strand,
# rs12 MAF >= 0.4, rs13 no GWAS frequency
frq_amb <- tribble(
  ~CHR, ~SNP,   ~A1, ~A2, ~MAF, ~NCHROBS,
  "1",  "rs10", "A", "T", 0.1,  1006L,
  "1",  "rs11", "C", "G", 0.2,  1006L,
  "1",  "rs12", "A", "T", 0.45, 1006L,
  "1",  "rs13", "G", "C", 0.1,  1006L
)
gwas_amb <- tribble(
  ~SNP,   ~CHR, ~A1, ~A2, ~FRQ, ~b,
  "rs10", "1",  "T", "A", 0.88, 0.1,
  "rs11", "1",  "C", "G", 0.79, 0.2,
  "rs12", "1",  "A", "T", 0.45, 0.3,
  "rs13", "1",  "G", "C", NA,   0.4
)

test_that("strand-ambiguous SNPs failing a step get no frequency", {
  out <- align_quiet(gwas_amb, frq_amb, by = c("CHR", "SNP"), freq_col = "freq",
                     data_frq_col = "FRQ")
  expect_equal(out$qc_status, c("pass", "ambiguous_strand_clash",
                                "ambiguous_high_maf", "no_frq"))
  expect_equal(out$freq, c(0.9, NA, NA, NA))
})

test_that("maf_max is passed to the check", {
  out <- align_quiet(gwas_amb, frq_amb, by = c("CHR", "SNP"), freq_col = "freq",
                     data_frq_col = "FRQ", maf_max = 0.5)
  expect_equal(out$qc_status[3], "pass")
})
