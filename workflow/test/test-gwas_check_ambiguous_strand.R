#--------------------------------------------------------------------------------------
#
#    test-gwas_check_ambiguous_strand.R
#      - Used in smr_functions.R, ctwas_functions.R and twas_weights_make_snplist.R
#        (functions in gwas_functions.R)
#
#--------------------------------------------------------------------------------------

library(testthat)
suppressMessages(library(dplyr))

test_that("is_strand_ambiguous flags A/T and C/G pairs only", {
  expect_equal(is_strand_ambiguous(c("A", "T", "C", "G", "A", "C", "AT"),
                                   c("T", "A", "G", "C", "G", "T", "A")),
               c(TRUE, TRUE, TRUE, TRUE, FALSE, FALSE, FALSE))
})

# Reference: .frq A1 and its frequency
snps <- tibble::tribble(
  ~id, ~a1, ~a2, ~frq,  ~ref_a1, ~ref_frq, ~expected,
  # non-ambiguous: never checked, even with clashing frequencies
  "s1", "A", "G", 0.90, "A",     0.10,     "not_ambiguous",
  # same labels, same strand
  "s2", "A", "T", 0.12, "A",     0.10,     "ambiguous_kept",
  # labels swapped, same strand: dataset A1 is the reference A2
  "s3", "T", "A", 0.88, "A",     0.10,     "ambiguous_kept",
  # same labels, opposite strand: frequency matches the complement
  "s4", "A", "T", 0.88, "A",     0.10,     "ambiguous_strand_clash",
  # MAF >= 0.4 in the dataset
  "s5", "C", "G", 0.45, "C",     0.30,     "ambiguous_high_maf",
  # MAF >= 0.4 in the reference only
  "s6", "C", "G", 0.30, "C",     0.60,     "ambiguous_high_maf",
  # exactly at the threshold is dropped
  "s7", "G", "C", 0.40, "G",     0.20,     "ambiguous_high_maf",
  # missing frequencies or no reference match
  "s8", "A", "T", NA,   "A",     0.10,     "ambiguous_no_frq",
  "s9", "A", "T", 0.10, NA,      NA,       "ambiguous_no_frq"
)

test_that("each strand-ambiguous case gets the expected status", {
  out <- with(snps, check_ambiguous_strand(a1, a2, frq, ref_a1, ref_frq))
  expect_equal(out, snps$expected)
})

test_that("maf_max moves the high-MAF cut-off", {
  out <- with(snps, check_ambiguous_strand(a1, a2, frq, ref_a1, ref_frq, maf_max = 0.5))
  expect_equal(out[snps$id %in% c("s5", "s6", "s7")],
               c("ambiguous_kept", "ambiguous_strand_clash", "ambiguous_kept"))
})
