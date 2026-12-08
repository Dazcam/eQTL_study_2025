#--------------------------------------------------------------------------------------
#
#    test-smr_qc_snps_against_ref.R
#      - Used in smr_format_gwas.R and smr_create_query.R (function in smr_functions.R;
#        needs check_snp_frq(), report_snp_qc() and is_strand_ambiguous() from
#        gwas_functions.R)
#
#--------------------------------------------------------------------------------------

library(testthat)
suppressMessages({
  library(dplyr)
  library(tibble)
})

# Run without the function's log output (messages and the printed QC table)
qc_quiet <- function(...) {
  out <- NULL
  invisible(capture.output(out <- suppressMessages(qc_snps_against_ref(...))))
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
# the GWAS (matched by rsID), rs5 absent from the reference, rs6 frequency 0.3 away
# from 1000G. FRQ is the GWAS's own frequency of its A1
gwas <- tribble(
  ~SNP,  ~CHR, ~A1, ~A2, ~FRQ, ~b,
  "rs1", "1",  "A", "G", 0.12, 0.1,
  "rs2", "1",  "T", "C", 0.78, -0.2,
  "rs3", "1",  "C", "T", 0.3,  0.3,
  "rs4", "1",  "T", "C", 0.4,  0.4,
  "rs5", "1",  "A", "G", 0.5,  0.5,
  "rs6", "1",  "A", "G", 0.4,  0.6
)

test_that("QC status follows the A1 and frequency of the input table", {
  out <- qc_quiet(gwas, frq, frq_col = "FRQ")
  expect_equal(out$qc_status, c("pass", "pass", "allele_mismatch", "pass",
                                "not_in_ref", "frq_diff"))
})

test_that("alleles, effects and the own frequency are not changed", {
  out <- qc_quiet(gwas, frq, frq_col = "FRQ")
  expect_equal(out$A1, gwas$A1)
  expect_equal(out$A2, gwas$A2)
  expect_equal(out$b, gwas$b)
  expect_equal(out$FRQ, gwas$FRQ)
})

test_that("only qc_status is added and row order is kept", {
  out <- qc_quiet(gwas, frq, frq_col = "FRQ")
  expect_equal(names(out), c(names(gwas), "qc_status"))
  expect_equal(out$SNP, gwas$SNP)
})

test_that("max_frq_diff is passed to the check", {
  out <- qc_quiet(gwas, frq, frq_col = "FRQ", max_frq_diff = 1)
  expect_equal(out$qc_status[6], "pass")
})

test_that("works on an eQTL table without CHR and another frequency column", {
  eqtl <- gwas |> select(SNP, A1, A2, b, Freq = FRQ)
  out <- qc_quiet(eqtl, frq, frq_col = "Freq")
  expect_equal(out$qc_status, c("pass", "pass", "allele_mismatch", "pass",
                                "not_in_ref", "frq_diff"))
})

test_that("rsIDs duplicated in the reference are not used", {
  frq_dup <- bind_rows(frq, tibble(CHR = "3", SNP = "rs1", A1 = "A", A2 = "G",
                                   MAF = 0.1, NCHROBS = 1006L))
  out <- qc_quiet(gwas, frq_dup, frq_col = "FRQ")
  expect_equal(nrow(out), nrow(gwas))
  expect_equal(out$qc_status[1], "not_in_ref")
  expect_equal(out$qc_status[2], "pass")
})

test_that("the log reports the QC table under the label", {
  invisible(capture.output(
    expect_message(qc_snps_against_ref(gwas, frq, frq_col = "FRQ", label = "GWAS"),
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

test_that("strand-ambiguous SNPs are classified by step", {
  out <- qc_quiet(gwas_amb, frq_amb, frq_col = "FRQ")
  expect_equal(out$qc_status, c("pass", "ambiguous_strand_clash",
                                "ambiguous_high_maf", "no_frq"))
})

test_that("maf_max is passed to the check", {
  out <- qc_quiet(gwas_amb, frq_amb, frq_col = "FRQ", maf_max = 0.5)
  expect_equal(out$qc_status[3], "pass")
})
