#--------------------------------------------------------------------------------------
#
#    test-repl_sc_harmonise_jang_to_pvar.R
#      - Used in repl_sc_beta_correlation.R, repl_sc_pi1_enrichment.R,
#        eqtl_sharing_classify.R (read_pvar_alleles, log_allele_status) and
#        eqtl_sharing_effect_sizes.R (functions in repl_sc_functions.R)
#
#--------------------------------------------------------------------------------------

library(testthat)

# Our pvar (with ## header lines and one rsID listed twice)
pvar_file <- tempfile(fileext = ".pvar")
writeLines(c("##fileformat=PVARv1.0", "##contig=<ID=chr1>",
             "#CHROM\tPOS\tID\tREF\tALT",
             "chr1\t100\trs1\tG\tA",
             "chr1\t200\trs2\tC\tT",
             "chr1\t300\trs3\tA\tT",
             "chr1\t400\trs4\tG\tA",
             "chr1\t500\trs5\tG\tA",
             "chr1\t501\trs5\tG\tC"), pvar_file)

pvar <- suppressMessages(read_pvar_alleles(pvar_file))

test_that("read_pvar_alleles() returns rsID, REF and ALT, dropping repeated rsIDs", {
  expect_equal(names(pvar), c("snp", "ref_my", "alt_my"))
  expect_equal(pvar$snp, c("rs1", "rs2", "rs3", "rs4"))
  expect_equal(pvar$ref_my[pvar$snp == "rs2"], "C")
})

test_that("read_pvar_alleles() logs how many repeated rsIDs were dropped", {
  expect_message(read_pvar_alleles(pvar_file), "1 rsIDs appearing more than once dropped")
})

# Jang rows. Beta is relative to `Allele`:
# rs1 aligned, beta for alt              -> +0.5
# rs1 aligned, beta for ref (Allele = G) -> -0.5 on Jang alt, aligned -> -0.5
# rs2 Jang ref/alt swapped (flipped)     -> Jang alt C: +0.4 -> our ALT T: -0.4
# rs3 A/T                                -> NA
# rs4 different alleles (mismatched)     -> NA
# rs9 not in our pvar                    -> NA
# rs1 Allele neither ref nor alt         -> NA
jang <- data.frame(
  snp    = c("rs1", "rs1", "rs2", "rs3", "rs4", "rs9", "rs1"),
  beta   = c(0.5, 0.5, 0.4, 0.3, 0.2, 0.1, 0.6),
  Allele = c("A", "G", "C", "T", "C", "A", "C"),
  ref    = c("G", "G", "T", "A", "G", "G", "G"),
  alt    = c("A", "A", "C", "T", "C", "A", "A")
)
harm <- harmonise_jang_to_pvar(jang$snp, jang$beta, jang$Allele, jang$ref, jang$alt, pvar)

test_that("Jang betas are put on our ALT", {
  expect_equal(harm$beta[1:3], c(0.5, -0.5, -0.4))
})

test_that("A/T or C/G, mismatched, missing and unknown-Allele rows get NA", {
  expect_true(all(is.na(harm$beta[4:7])))
})

test_that("allele status is returned per row", {
  expect_equal(harm$allele_status,
               c("aligned", "aligned", "flipped", "palindromic_unresolved",
                 "mismatched", "missing_allele_info", "missing_allele_info"))
})

test_that("log_allele_status() reports the counts and the usable number", {
  expect_message(log_allele_status(harm$allele_status, "Test"), "usable \\(aligned or flipped\\): 3 / 7")
})
