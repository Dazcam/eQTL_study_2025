#--------------------------------------------------------------------------------------
#
#    test-ctwas_align_gwas_to_ref.R
#      - Used in ctwas_run.R (function in ctwas_functions.R; needs gwas_functions.R)
#
#--------------------------------------------------------------------------------------

library(testthat)
suppressMessages({
  library(dplyr)
  library(tibble)
  library(stringr)
})

# Reference .bim alleles (A1 = ALT, A2 = REF) and the .frq from the same files
# (MAF = frequency of the .bim A1)
ref_bim <- tribble(
  ~Chr, ~SNP,  ~CM, ~BP, ~A1, ~A2,
  1,    "rs1", 0,   100, "A", "G",
  1,    "rs2", 0,   200, "C", "T",
  1,    "rs3", 0,   300, "A", "C",
  1,    "rs4", 0,   400, "G", "T",
  1,    "rs6", 0,   600, "A", "T",
  1,    "rs7", 0,   700, "C", "G",
  1,    "rs8", 0,   800, "A", "T",
  1,    "rs9", 0,   900, "A", "G"
)
ref_frq <- tribble(
  ~CHR, ~SNP,  ~A1, ~A2, ~MAF, ~NCHROBS,
  "1",  "rs1", "A", "G", 0.10, 1006L,
  "1",  "rs2", "C", "T", 0.20, 1006L,
  "1",  "rs3", "A", "C", 0.30, 1006L,
  "1",  "rs4", "G", "T", 0.25, 1006L,
  "1",  "rs6", "A", "T", 0.10, 1006L,
  "1",  "rs7", "C", "G", 0.20, 1006L,
  "1",  "rs8", "A", "T", 0.45, 1006L,
  "1",  "rs9", "A", "G", 0.10, 1006L
)

# rs1 aligned, rs2 and rs4 flipped, rs3 different alleles, rs5 not in 1000G,
# rs6 A/T aligned, rs7 G/C flipped (same strand), rs8 A/T with MAF >= 0.4,
# rs9 frequency 0.4 away from 1000G. FRQ is the GWAS frequency of its A1
toy_gwas <- tribble(
  ~SNP,  ~CHR, ~A1, ~A2, ~FRQ, ~Z,
  "rs1", "1",  "A", "G", 0.12,  2.0,
  "rs2", "1",  "T", "C", 0.79,  3.0,
  "rs3", "1",  "G", "T", 0.30,  1.5,
  "rs4", "1",  "T", "G", 0.74, -4.0,
  "rs5", "1",  "A", "C", 0.50,  1.0,
  "rs6", "1",  "A", "T", 0.11,  0.5,
  "rs7", "1",  "G", "C", 0.81, -0.5,
  "rs8", "1",  "A", "T", 0.45,  0.7,
  "rs9", "1",  "A", "G", 0.50,  0.9
)

# Run without the function's log output (messages and the printed tables)
align_quiet <- function(gwas, frq = ref_frq, bim = ref_bim, ...) {
  out <- NULL
  invisible(capture.output(out <- suppressMessages(align_gwas_to_ref(gwas, frq, bim, ...))))
  out
}

test_that("output has the cTWAS z_snp columns", {
  expect_equal(names(align_quiet(toy_gwas)), c("id", "A1", "A2", "z"))
})

test_that("only SNPs passing the 1000G QC are kept, A/T and C/G included", {
  expect_equal(sort(align_quiet(toy_gwas)$id), c("rs1", "rs2", "rs4", "rs6", "rs7"))
})

test_that("aligned SNPs are unchanged", {
  out <- align_quiet(toy_gwas) |> filter(id %in% c("rs1", "rs6")) |> arrange(id)
  expect_equal(out$A1, c("A", "A"))
  expect_equal(out$A2, c("G", "T"))
  expect_equal(out$z,  c(2.0, 0.5))
})

test_that("flipped SNPs take the reference alleles and the opposite sign of Z", {
  out <- align_quiet(toy_gwas) |> filter(id %in% c("rs2", "rs4", "rs7")) |> arrange(id)
  expect_equal(out$A1, c("C", "G", "C"))
  expect_equal(out$A2, c("T", "T", "G"))
  expect_equal(out$z,  c(-3.0, 4.0, 0.5))
})

test_that("no SNP ends up with A1 equal to A2 (allele swap regression)", {
  out <- align_quiet(toy_gwas)
  expect_false(any(out$A1 == out$A2))
})

test_that("QC thresholds are passed on", {
  expect_true("rs8" %in% align_quiet(toy_gwas, maf_max = 0.5)$id)
  expect_true("rs9" %in% align_quiet(toy_gwas, max_frq_diff = 1)$id)
})

test_that("SNPs passing the QC but missing from the .bim are removed", {
  out <- align_quiet(toy_gwas, bim = filter(ref_bim, SNP != "rs1"))
  expect_false("rs1" %in% out$id)
})

test_that("SNPs with a missing or blank value are dropped", {
  gwas_na <- toy_gwas |>
    mutate(Z  = if_else(SNP == "rs1", NA_real_, Z),
           A2 = if_else(SNP == "rs6", "", A2))
  out <- align_quiet(gwas_na)
  expect_equal(sort(out$id), c("rs2", "rs4", "rs7"))
})

test_that("the log reports the QC table and the final SNP count", {
  invisible(capture.output({
    expect_message(align_gwas_to_ref(toy_gwas, ref_frq, ref_bim),
                   "=== GWAS SNP QC against 1000G \\(9 SNPs in\\) ===")
    expect_message(align_gwas_to_ref(toy_gwas, ref_frq, ref_bim),
                   "Final number of SNPs in GWAS: 5 \\(A/T or C/G: 2\\)")
  }))
})
