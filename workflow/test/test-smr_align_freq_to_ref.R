#--------------------------------------------------------------------------------------
#
#    test-smr_align_freq_to_ref.R
#      - Used in smr_format_gwas.R and smr_create_query.R (function in smr_functions.R;
#        needs check_ambiguous_strand() from gwas_functions.R)
#
#--------------------------------------------------------------------------------------

library(testthat)
suppressMessages({
  library(dplyr)
  library(tibble)
})

# Run without the function's log output (messages and the printed status table)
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
  "2",  "rs4", "T", "C", 0.4,  1006L
)

# rs1 aligned, rs2 flipped, rs3 different alleles, rs4 on another chromosome in the
# GWAS (no CHR + SNP match), rs5 absent from the reference. FRQ is the GWAS's own
# frequency of its A1 (not used for these non-ambiguous SNPs)
gwas <- tribble(
  ~SNP,  ~CHR, ~A1, ~A2, ~FRQ, ~b,
  "rs1", "1",  "A", "G", 0.1,  0.1,
  "rs2", "1",  "T", "C", 0.8,  -0.2,
  "rs3", "1",  "C", "T", 0.3,  0.3,
  "rs4", "1",  "T", "C", 0.4,  0.4,
  "rs5", "1",  "A", "G", 0.5,  0.5
)

test_that("status and frequency follow the A1 of the input table (GWAS mode)", {
  out <- align_quiet(gwas, frq, by = c("CHR", "SNP"), freq_col = "freq", data_frq_col = "FRQ")
  expect_equal(out$allele_status,
               c("aligned", "flipped", "mismatched", "mismatched", "mismatched"))
  expect_equal(out$freq, c(0.1, 0.8, NA, NA, NA))
})

test_that("alleles and effects are not changed", {
  out <- align_quiet(gwas, frq, by = c("CHR", "SNP"), freq_col = "freq", data_frq_col = "FRQ")
  expect_equal(out$A1, gwas$A1)
  expect_equal(out$A2, gwas$A2)
  expect_equal(out$b, gwas$b)
})

test_that("reference columns are dropped and row order is kept", {
  out <- align_quiet(gwas, frq, by = c("CHR", "SNP"), freq_col = "freq", data_frq_col = "FRQ")
  expect_equal(names(out), c(names(gwas), "allele_status", "strand_status", "freq"))
  expect_equal(out$SNP, gwas$SNP)
})

test_that("keep_unmatched keeps the existing frequency for unmatched SNPs (eQTL mode)", {
  eqtl <- gwas |> select(SNP, A1, A2, b, af = FRQ) |> mutate(Freq = c(0.15, 0.75, 0.35, 0.45, 0.55))
  out <- align_quiet(eqtl, frq, by = "SNP", freq_col = "Freq", data_frq_col = "af",
                     keep_unmatched = TRUE)
  # rs4 matches on SNP alone here, so it is aligned
  expect_equal(out$allele_status,
               c("aligned", "flipped", "mismatched", "aligned", "mismatched"))
  expect_equal(out$Freq, c(0.1, 0.8, 0.35, 0.4, 0.55))
})

test_that("the log reports the status counts under the label", {
  invisible(capture.output(
    expect_message(align_freq_to_ref(gwas, frq, by = c("CHR", "SNP"), freq_col = "freq",
                                     data_frq_col = "FRQ", label = "GWAS"),
                   "=== GWAS frequency alignment summary ===")
  ))
})


# Strand-ambiguous SNPs: rs10 same strand (kept), rs11 opposite strand, rs12 MAF >= 0.4,
# rs13 aligned but no GWAS frequency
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

test_that("strand-ambiguous SNPs failing the frequency check get no frequency", {
  out <- align_quiet(gwas_amb, frq_amb, by = c("CHR", "SNP"), freq_col = "freq",
                     data_frq_col = "FRQ")
  expect_equal(out$strand_status, c("ambiguous_kept", "ambiguous_strand_clash",
                                    "ambiguous_high_maf", "ambiguous_no_frq"))
  expect_equal(out$allele_status, c("flipped", rep("ambiguous_dropped", 3)))
  expect_equal(out$freq, c(0.9, NA, NA, NA))
})

test_that("maf_max is passed to the strand check", {
  out <- align_quiet(gwas_amb, frq_amb, by = c("CHR", "SNP"), freq_col = "freq",
                     data_frq_col = "FRQ", maf_max = 0.5)
  expect_equal(out$strand_status[3], "ambiguous_kept")
})
