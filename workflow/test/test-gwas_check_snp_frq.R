#--------------------------------------------------------------------------------------
#
#    test-gwas_check_snp_frq.R
#      - Used in smr_functions.R (qc_snps_against_ref()); TWAS weights and cTWAS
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

# Reference (.frq): ref_a1, ref_a2 and ref_frq = frequency of ref_a1
snps <- tibble::tribble(
  ~id,   ~a1, ~a2, ~frq, ~ref_a1, ~ref_a2, ~ref_frq, ~expected,
  "s1",  "A", "G", 0.12, "A",     "G",     0.10,     "pass",
  # swapped labels: dataset frequency of the reference A1 is 1 - 0.88
  "s2",  "G", "A", 0.88, "A",     "G",     0.10,     "pass",
  # not in the reference / other alleles / strand complement (not matched)
  "s3",  "A", "G", 0.10, NA,      NA,      NA,       "not_in_ref",
  "s4",  "A", "C", 0.10, "A",     "G",     0.10,     "allele_mismatch",
  "s5",  "T", "C", 0.10, "A",     "G",     0.10,     "allele_mismatch",
  # non-ambiguous with no frequency (max_diff < 1, so the check needs it)
  "s6",  "A", "G", NA,   "A",     "G",     0.10,     "no_frq",
  # A/T and C/G
  "s7",  "A", "T", 0.12, "A",     "T",     0.10,     "pass",
  "s8",  "T", "A", 0.88, "A",     "T",     0.10,     "pass",
  "s9",  "A", "T", 0.88, "A",     "T",     0.10,     "ambiguous_strand_clash",
  "s10", "C", "G", 0.45, "C",     "G",     0.30,     "ambiguous_high_maf",
  "s11", "C", "G", 0.30, "C",     "G",     0.60,     "ambiguous_high_maf",
  "s12", "G", "C", 0.40, "G",     "C",     0.20,     "ambiguous_high_maf",
  "s13", "A", "T", NA,   "A",     "T",     0.10,     "no_frq",
  # frequency difference: 0.35 vs 0.10 fails; 0.29 vs 0.10 passes
  "s14", "A", "G", 0.35, "A",     "G",     0.10,     "frq_diff",
  "s15", "A", "G", 0.29, "A",     "G",     0.10,     "pass",
  # A/T same strand but 0.30 apart
  "s16", "A", "T", 0.35, "A",     "T",     0.05,     "frq_diff"
)

test_that("each SNP gets the first QC step it fails", {
  out <- with(snps, check_snp_frq(a1, a2, frq, ref_a1, ref_a2, ref_frq))
  expect_equal(out, snps$expected)
  expect_true(all(out %in% snp_qc_steps))
})

test_that("max_diff = 1 switches off the frequency check for non-ambiguous SNPs", {
  out <- with(snps, check_snp_frq(a1, a2, frq, ref_a1, ref_a2, ref_frq, max_diff = 1))
  expect_equal(out[snps$id %in% c("s6", "s14", "s16")], c("pass", "pass", "pass"))
  expect_equal(out[snps$id == "s13"], "no_frq")
})

test_that("maf_max moves the A/T and C/G cut-off; 0 drops them all", {
  out <- with(snps, check_snp_frq(a1, a2, frq, ref_a1, ref_a2, ref_frq, maf_max = 0.5))
  expect_equal(out[snps$id %in% c("s10", "s11", "s12")],
               c("pass", "ambiguous_strand_clash", "pass"))
  out0 <- with(snps, check_snp_frq(a1, a2, frq, ref_a1, ref_a2, ref_frq, maf_max = 0))
  expect_equal(out0[snps$id %in% c("s7", "s8")], rep("ambiguous_high_maf", 2))
})

test_that("report_snp_qc counts removals in step order", {
  status <- with(snps, check_snp_frq(a1, a2, frq, ref_a1, ref_a2, ref_frq))
  invisible(capture.output(suppressMessages(
    tbl <- report_snp_qc(status, is_strand_ambiguous(snps$a1, snps$a2), "test",
                         maf_max = 0.4, max_diff = 0.2))))
  expect_equal(tbl$step, head(snp_qc_steps, -1))
  expect_equal(tbl$removed, c(1L, 2L, 2L, 3L, 1L, 2L))
  expect_equal(tail(tbl$remaining, 1), sum(status == "pass"))
})
